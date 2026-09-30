#include "headers/ICTools/ifp_ensemble.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <tuple>
#include <unordered_map>

#include "headers/ICCore/legacy_bridge.h"
#include "headers/ICMole/complex.h"
#include "headers/ICMole/cycle.h"
#include "headers/ICMole/residu.h"
#include "headers/ICPars/molereader.h"
#include "headers/ICTools/switch.h"

using namespace std;
using namespace ICMole;

namespace IFPInternal {

namespace {

// Topology index of each legacy atom of an entity (lookup only, never
// iterated: the order always comes from the topology)
using AtomIndexMap = std::unordered_map<const Atom*, ICCore::AtomIndex>;

AtomIndexMap indexAtoms(const std::vector<Molecule*>& molecules) {
    AtomIndexMap index;
    ICCore::AtomIndex a = 0;
    for (const Molecule* mol : molecules)
        for (auto itA = mol->firstAtom(); itA != mol->lastAtom(); ++itA)
            index.emplace(*itA, a++);
    return index;
}

// Receptor entity: legacy complex of its first structure (perceived once),
// moved to each of its conformations
struct ReceptorEntity {
    std::size_t                   entity = 0;  // index in the registry
    std::unique_ptr<Complex>      complex;
    std::vector<Molecule*>        molecules;   // complex molecules, load order
    std::unique_ptr<Interactions> interactions;
    AtomIndexMap                  atomIndex;
    // Position of each IFP residue in the common layout
    std::unordered_map<const Residu*, std::size_t> layoutPosition;
};

// Ligand entity: legacy molecule of its first record, moved to each conformation
struct LigandEntity {
    std::size_t               entity = 0;
    std::unique_ptr<Molecule> molecule;
    std::vector<Molecule*>    molecules;       // {molecule}
    AtomIndexMap              atomIndex;
};

// IFP residues of all receptors: same bit layout for every file of a run
struct Layout {
    short       bitsPerResidue = 11;
    std::size_t numResidues    = 0;
    std::string definition;
};

// Unique interaction of a complex: type and atoms (topology indices, sorted)
struct InteractionKey {
    unsigned int                   type = 0;
    std::vector<ICCore::AtomIndex> receptor;
    std::vector<ICCore::AtomIndex> ligand;

    bool operator<(const InteractionKey& other) const {
        return std::tie(type, receptor, ligand) < std::tie(other.type, other.receptor, other.ligand);
    }
};

// Output of one complex (receptor entity, ligand entity), written at the end
struct ComplexOutput {
    std::map<InteractionKey, std::size_t> ids;
    std::vector<std::string> interactions;  // line of interaction ID k at k-1
    std::vector<std::string> values;
    std::vector<std::string> bits;
};

void warnIfPerceptionDiffers(const ICCore::Topology& reference,
                             const ICCore::Topology& other,
                             const std::string& what) {
    const ICCore::AnnotationDifferences diff = reference.annotationDifferences(other);
    if (!diff.any()) return;

    cerr << "WARNING|IFP: " << what
         << ": perceived properties differ from the first conformation of the same topology ("
         << diff.atoms << " atom(s), " << diff.groups << " ring(s), " << diff.residues
         << " residue(s)); those of the first conformation are used" << endl;
}

void loadReceptors(const EnsembleInputs& inputs,
                   const IFPOptions& options,
                   ICCore::EntityRegistry& registry,
                   std::vector<ReceptorEntity>& receptors,
                   std::vector<ICCore::ConformationRef>& refs) {

    for (const std::string& file : inputs.receptorFiles) {
        // Every record of the file is part of the receptor, as in the
        // protein + ligand mode
        auto complex = std::make_unique<Complex>();
        MoleReader reader;
        reader.loadNewFile(file);
        const bool isMOL2 = reader.get_format_file() == FileFormat::MOL2;
        reader.loadInComplex(*complex, MoleType::PROTEIN);

        if (complex->getMole(MoleType::PROTEIN) == nullptr) {
            throw MoleExcept(9020102, "IChem::IFP", "No protein found in " + file);
        }

        std::vector<Molecule*> molecules(complex->firstMole(), complex->lastMole());
        const std::vector<const Molecule*> constMolecules(molecules.begin(), molecules.end());

        ICCore::LegacyPreparation prepared;
        prepared.atomTypes    = isMOL2;
        prepared.residueTypes = isMOL2;
        prepared.rings        = isMOL2;

        ICCore::Record record = ICCore::recordFromLegacy(
            constMolecules, {file, 0, molecules.front()->getName()}, prepared);
        const std::shared_ptr<const ICCore::Topology> topology = record.topology;
        const ICCore::ConformationRef ref =
            registry.add(topology, std::move(record.conformation), ICCore::EntityRole::RECEPTOR);
        refs.push_back(ref);

        if (ref.conformation != 0) {
            warnIfPerceptionDiffers(registry.entity(ref.entity).topology(), *topology, "receptor " + file);
            continue;
        }

        ReceptorEntity receptor;
        receptor.entity       = ref.entity;
        receptor.molecules    = molecules;
        receptor.atomIndex    = indexAtoms(molecules);
        receptor.interactions = std::make_unique<Interactions>(*complex);
        applyOverrides(*receptor.interactions, options.overrides);
        receptor.interactions->detectIFPTypes(options.bitMask);
        receptor.interactions->setCanonicalOrder(true);
        receptor.interactions->setStackMerge(options.stackMerge);
        receptor.complex      = std::move(complex);
        receptors.push_back(std::move(receptor));
    }
}

void loadLigands(const EnsembleInputs& inputs,
                 ICCore::EntityRegistry& registry,
                 std::vector<LigandEntity>& ligands,
                 std::vector<ICCore::ConformationRef>& refs) {

    for (const std::string& file : inputs.ligandFiles) {
        ICCore::LegacyFileSource source(file, MoleType::LIGAND);
        ICCore::Record record;

        while (source.next(record)) {
            const std::shared_ptr<const ICCore::Topology> topology = record.topology;
            const std::size_t recordIndex = record.conformation.info().record;
            const ICCore::ConformationRef ref =
                registry.add(topology, std::move(record.conformation), ICCore::EntityRole::LIGAND);
            refs.push_back(ref);
            record = ICCore::Record{};

            if (ref.conformation != 0) {
                warnIfPerceptionDiffers(registry.entity(ref.entity).topology(), *topology,
                                        "ligand " + file + " record " + std::to_string(recordIndex + 1));
                continue;
            }

            LigandEntity ligand;
            ligand.entity    = ref.entity;
            ligand.molecule  = source.takeLastMolecule();
            ligand.molecules = {ligand.molecule.get()};
            ligand.atomIndex = indexAtoms(ligand.molecules);
            ligands.push_back(std::move(ligand));
        }
    }

    if (refs.empty()) {
        throw MoleExcept(9020102, "IChem::IFP", "No ligand found in the -l files");
    }
}

// Receptors in input order, residues in fingerprint order: a residue is new
// when its (chain, number, name, occurrence) was not seen in a previous
// receptor. With one receptor this is the protein + ligand mode layout.
Layout buildLayout(std::vector<ReceptorEntity>& receptors, unsigned int bitMask) {
    Layout layout;
    layout.bitsPerResidue = ifpBitsPerResidue(bitMask);

    using ResidueKey = std::tuple<std::string, int, std::string, std::size_t>;
    std::map<ResidueKey, std::size_t> positions;

    for (ReceptorEntity& receptor : receptors) {
        std::map<std::tuple<std::string, int, std::string>, std::size_t> occurrences;

        for (const Residu* res : ifpResidues(*receptor.complex)) {
            const auto id = std::make_tuple(res->getChainName(), res->getFNum(), res->getName());
            const ResidueKey key = std::tuple_cat(id, std::make_tuple(occurrences[id]++));

            const auto [it, inserted] = positions.emplace(key, positions.size());
            if (inserted) layout.definition += ifpResidueLabel(*res, layout.bitsPerResidue);
            receptor.layoutPosition.emplace(res, it->second);
        }
    }

    layout.numResidues = positions.size();
    return layout;
}

// Atoms of one side of an interaction: the atom itself, the ring of a ring
// centre, or all the rings of a merged stacking
std::vector<const Atom*> sideAtoms(Atom* ref, const AtomList& merged, bool stackMerged) {
    if (stackMerged) return {merged.begin(), merged.end()};

    const Cycle* cycle = ref->getParent().getCycleFromCenter(ref);
    if (cycle == nullptr) return {ref};
    return {cycle->first(), cycle->end()};
}

std::vector<ICCore::AtomIndex> keyAtoms(const std::vector<const Atom*>& atoms, const AtomIndexMap& index) {
    std::vector<ICCore::AtomIndex> key;
    key.reserve(atoms.size());
    for (const Atom* atm : atoms) key.push_back(index.at(atm));
    std::sort(key.begin(), key.end());
    return key;
}

// Residue as in the legacy listing, without its padding: "MET 258-A"
std::string residueName(const Residu* res) {
    if (res == nullptr) return "-";
    return res->getName() + ' ' + std::to_string(res->getFNum()) + '-' + res->getChainName();
}

// "names <TAB> serials <TAB> residue", ring atoms separated by commas
std::string describeSide(const std::vector<const Atom*>& atoms) {
    std::string names;
    std::string serials;
    for (std::size_t k = 0; k < atoms.size(); ++k) {
        if (k != 0) {
            names   += ',';
            serials += ',';
        }
        names   += atoms[k]->getName();
        serials += std::to_string(atoms[k]->getFNum());
    }
    return names + '\t' + serials + '\t' + residueName(atoms.front()->getResidu());
}

std::string fixed(double value, int decimals) {
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(decimals) << value;
    return oss.str();
}

void computePair(ReceptorEntity& receptor, std::size_t i,
                 LigandEntity& ligand, std::size_t j,
                 const Layout& layout, const IFPOptions& options,
                 ComplexOutput& output) {

    InterResults result;
    receptor.interactions->detectInteractions(*ligand.molecule, result, true, options.oldHydrophobic);

    const std::string pair = std::to_string(i + 1) + '\t' + std::to_string(j + 1);
    Fingerprint ifp(static_cast<unsigned int>(layout.numResidues * static_cast<std::size_t>(layout.bitsPerResidue)));

    for (const InterPoint& ip : result.listInters) {
        if (ip.merged_to != -1) continue;

        const auto position = receptor.layoutPosition.find(ifpResidueOf(ip));
        const int bit = ifpInteractionBit(ip.interaction);
        if (position != receptor.layoutPosition.end() && ifpBitActive(options.bitMask, bit)) {
            ifp.bitOn(static_cast<unsigned int>(position->second * static_cast<std::size_t>(layout.bitsPerResidue)
                                                + static_cast<std::size_t>(bit)));
        }

        const std::vector<const Atom*> receptorAtoms = sideAtoms(ip.Prot_Ref, ip.mergedProtAtoms, ip.stackMerged);
        const std::vector<const Atom*> ligandAtoms   = sideAtoms(ip.Lig_Ref,  ip.mergedLigAtoms,  ip.stackMerged);

        InteractionKey key{ip.interaction,
                           keyAtoms(receptorAtoms, receptor.atomIndex),
                           keyAtoms(ligandAtoms, ligand.atomIndex)};
        const auto [it, inserted] = output.ids.emplace(std::move(key), output.ids.size() + 1);
        const std::string id = std::to_string(it->second);
        if (inserted) {
            output.interactions.push_back(id + '\t' + interactionName(ip.interaction) + '\t'
                                          + describeSide(receptorAtoms) + '\t'
                                          + describeSide(ligandAtoms));
        }

        const std::string angle = (ip.angle != -100000) ? fixed(ip.angle * 180 / M_PI, 2) : std::string("/");
        output.values.push_back(id + '\t' + pair + '\t' + fixed(ip.dist, 3) + '\t' + angle);
    }

    output.bits.push_back(pair + '\t' + ifp.toString());
}

std::string modeName(std::size_t numReceptors, std::size_t numLigands, Pairing pairing) {
    if (pairing == Pairing::PAIRED) return "paired";
    if (numReceptors == 1 && numLigands == 1) return "1v1";
    if (numReceptors == 1 || numLigands == 1) return "1vall";
    return "allvall";
}

void writeConformations(std::ostream& out, const ICCore::Entity& entity) {
    for (std::size_t c = 0; c < entity.numConformations(); ++c) {
        const ICCore::ConformationInfo& info = entity.conformation(c).info();
        out << "# " << c + 1 << '\t' << info.source << ':' << info.record + 1 << '\t' << info.name << '\n';
    }
}

void writeComplex(const std::filesystem::path& directory,
                  std::size_t r, std::size_t l,
                  const ICCore::Entity& receptor, const ICCore::Entity& ligand,
                  const Layout& layout, const std::string& mode,
                  const IFPOptions& options, const ComplexOutput& output) {

    const std::string name = "IFP_R" + std::to_string(r + 1) + "_L" + std::to_string(l + 1);

    const std::filesystem::path listingPath = directory / (name + ".txt");
    std::ofstream listing(listingPath);
    if (!listing) {
        throw MoleExcept(9020108, "IChem::IFP", "Cannot write " + listingPath.string());
    }
    listing << "# IChem " << ICHEM_VERSION << " IFP\n"
            << "# mode\t" << mode << '\n'
            << "# fingerprint\t" << options.profileName << '\n'
            << "# receptor conformations (R" << r + 1 << ")\n";
    writeConformations(listing, receptor);
    listing << "# ligand conformations (L" << l + 1 << ")\n";
    writeConformations(listing, ligand);
    listing << "# IFP definition\n" << layout.definition << '\n'
            << "# interactions\n"
            << "ID\ttype\treceptor_atoms\treceptor_serials\treceptor_residue"
               "\tligand_atoms\tligand_serials\tligand_residue\n";
    for (const std::string& line : output.interactions) listing << line << '\n';
    listing << "# values\n"
            << "ID\ti\tj\tdistance\tangle\n";
    for (const std::string& line : output.values) listing << line << '\n';

    const std::filesystem::path bitsPath = directory / (name + ".bits");
    std::ofstream bits(bitsPath);
    if (!bits) {
        throw MoleExcept(9020108, "IChem::IFP", "Cannot write " + bitsPath.string());
    }
    for (const std::string& line : output.bits) bits << line << '\n';
}

} // namespace



bool isEnsembleForm(const std::vector<std::string>& inputValues) {
    return std::any_of(inputValues.begin(), inputValues.end(), [](const std::string& token) {
        return token == "-r" || token == "-l" || token == "-o";
    });
}

EnsembleInputs parseEnsembleInputs(const std::vector<std::string>& inputValues) {
    EnsembleInputs inputs;
    std::vector<std::string>* list = nullptr;
    bool expectDirectory = false;
    bool directoryGiven  = false;

    for (const std::string& token : inputValues) {
        if (expectDirectory) {
            inputs.outputDir = token;
            expectDirectory = false;
            continue;
        }
        if (token == "-r") {
            list = &inputs.receptorFiles;
        }
        else if (token == "-l") {
            list = &inputs.ligandFiles;
        }
        else if (token == "-o") {
            if (directoryGiven) {
                throw MoleExcept(9020101, "IChem::IFP", "Option -o given twice");
            }
            directoryGiven  = true;
            expectDirectory = true;
            list = nullptr;
        }
        else if (!token.empty() && token[0] == '-') {
            throw MoleExcept(9020101, "IChem::IFP",
                             "Unknown IFP input option " + token + " (expected -r, -l or -o)");
        }
        else if (list == nullptr) {
            throw MoleExcept(9020101, "IChem::IFP", "File " + token + " given outside of the -r / -l lists");
        }
        else {
            list->push_back(token);
        }
    }

    if (expectDirectory) {
        throw MoleExcept(9020101, "IChem::IFP", "Option -o requires a directory");
    }
    if (inputs.receptorFiles.empty()) {
        throw MoleExcept(9020101, "IChem::IFP", "No receptor file given (-r)");
    }
    if (inputs.ligandFiles.empty()) {
        throw MoleExcept(9020101, "IChem::IFP", "No ligand file given (-l)");
    }
    return inputs;
}

void runEnsembleIFP(const EnsembleInputs& inputs, const IFPOptions& options) {

    ICCore::EntityRegistry registry;
    std::vector<ReceptorEntity> receptors;
    std::vector<LigandEntity>   ligands;
    std::vector<ICCore::ConformationRef> receptorRefs;
    std::vector<ICCore::ConformationRef> ligandRefs;

    loadReceptors(inputs, options, registry, receptors, receptorRefs);
    loadLigands(inputs, registry, ligands, ligandRefs);

    if (options.pairing == Pairing::PAIRED && receptorRefs.size() != ligandRefs.size()) {
        throw MoleExcept(9020107, "IChem::IFP",
                         "-multi paired needs as many receptor structures (" + std::to_string(receptorRefs.size())
                         + ") as ligand conformations (" + std::to_string(ligandRefs.size()) + ")");
    }

    const Layout layout = buildLayout(receptors, options.bitMask);

    // Registry entity -> position in receptors / ligands
    std::unordered_map<std::size_t, std::size_t> receptorSlot;
    std::unordered_map<std::size_t, std::size_t> ligandSlot;
    for (std::size_t r = 0; r < receptors.size(); ++r) receptorSlot.emplace(receptors[r].entity, r);
    for (std::size_t l = 0; l < ligands.size(); ++l)   ligandSlot.emplace(ligands[l].entity, l);

    // Complexes (receptor slot, ligand slot), written in this order
    std::map<std::pair<std::size_t, std::size_t>, ComplexOutput> outputs;

    // Current conformation of each receptor (its KD-tree is built once per conformation)
    std::vector<std::size_t> receptorConformation(receptors.size(), std::numeric_limits<std::size_t>::max());
    auto moveReceptor = [&](std::size_t r, std::size_t i) {
        if (receptorConformation[r] == i) return;
        ReceptorEntity& receptor = receptors[r];
        ICCore::applyConformation(registry.entity(receptor.entity).conformation(i), receptor.molecules);
        receptor.interactions->prepareReceptor();
        receptorConformation[r] = i;
    };
    auto moveLigand = [&](std::size_t l, std::size_t j) {
        LigandEntity& ligand = ligands[l];
        ICCore::applyConformation(registry.entity(ligand.entity).conformation(j), ligand.molecules);
    };

    if (options.pairing == Pairing::CROSS) {
        for (std::size_t r = 0; r < receptors.size(); ++r) {
            const std::size_t numI = registry.entity(receptors[r].entity).numConformations();
            for (std::size_t i = 0; i < numI; ++i) {
                moveReceptor(r, i);
                for (std::size_t l = 0; l < ligands.size(); ++l) {
                    const std::size_t numJ = registry.entity(ligands[l].entity).numConformations();
                    for (std::size_t j = 0; j < numJ; ++j) {
                        moveLigand(l, j);
                        computePair(receptors[r], i, ligands[l], j, layout, options, outputs[{r, l}]);
                    }
                }
            }
        }
    }
    else {
        for (std::size_t k = 0; k < receptorRefs.size(); ++k) {
            const std::size_t r = receptorSlot.at(receptorRefs[k].entity);
            const std::size_t l = ligandSlot.at(ligandRefs[k].entity);
            const std::size_t i = receptorRefs[k].conformation;
            const std::size_t j = ligandRefs[k].conformation;
            moveReceptor(r, i);
            moveLigand(l, j);
            computePair(receptors[r], i, ligands[l], j, layout, options, outputs[{r, l}]);
        }
    }

    std::filesystem::path directory(inputs.outputDir);
    try {
        std::filesystem::create_directories(directory);
    }
    catch (const std::filesystem::filesystem_error& e) {
        throw MoleExcept(9020108, "IChem::IFP", "Cannot create " + inputs.outputDir + ": " + e.what());
    }

    const std::string mode = modeName(receptorRefs.size(), ligandRefs.size(), options.pairing)
                           + (options.pairing == Pairing::CROSS ? "\tcross" : "");
    for (const auto& [slots, output] : outputs) {
        writeComplex(directory, slots.first, slots.second,
                     registry.entity(receptors[slots.first].entity),
                     registry.entity(ligands[slots.second].entity),
                     layout, mode, options, output);
    }
}

} // namespace IFPInternal
