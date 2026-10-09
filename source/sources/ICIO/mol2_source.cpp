#include "headers/ICIO/mol2_source.h"

#include <vector>

#include "headers/ICCore/topology_builder.h"

namespace ICIO
{

namespace
{

/** @brief Residue placeholder of the atoms whose substructure is not found */
constexpr std::uint32_t PLACEHOLDER = ICCore::NO_INDEX;

}

ICCore::Record buildRecord(std::span<const Mol2Molecule> molecules, ICCore::ConformationInfo info,
                           const ICCore::PerceptionPipeline* pipeline, const ICCore::PerceptionOptions& options)
{
    ICCore::TopologyBuilder builder;

    // Chains, then residues, of each molecule
    std::vector<std::vector<ICCore::ResidueIndex>> residues(molecules.size());
    std::size_t numAtoms = 0;
    for (std::size_t m = 0; m < molecules.size(); ++m)
    {
        std::vector<ICCore::ChainIndex> chains;
        for (const std::string& chain : molecules[m].chains) chains.push_back(builder.addChain(chain));
        for (const Mol2Molecule::Residue& residue : molecules[m].residues)
            residues[m].push_back(builder.addResidue(residue.name, residue.number, chains[residue.chain]));
        numAtoms += molecules[m].atoms.size();
    }

    // Atoms; the placeholder residue of a molecule is created when first used
    ICCore::Conformation conformation(numAtoms, std::move(info));
    std::vector<std::size_t> offsets;
    ICCore::AtomIndex a = 0;
    for (std::size_t m = 0; m < molecules.size(); ++m)
    {
        offsets.push_back(a);
        builder.startMolecule();
        ICCore::ResidueIndex placeholder = ICCore::NO_INDEX;
        for (const Mol2Molecule::Atom& atom : molecules[m].atoms)
        {
            ICCore::ResidueIndex residue;
            if (atom.residue != PLACEHOLDER)
            {
                residue = residues[m][atom.residue];
            }
            else
            {
                if (placeholder == ICCore::NO_INDEX)
                    placeholder = builder.addResidue("UNK", 1000, builder.addChain("XX"), true);
                residue = placeholder;
            }

            ICCore::AtomInput input;
            input.name          = atom.name;
            input.type          = atom.type;
            input.atomicNumber  = atom.atomicNumber;
            input.serial        = atom.serial;
            input.partialCharge = atom.charge;
            input.residue       = residue;
            builder.addAtom(std::move(input));
            conformation.setPosition(a++, atom.position);
        }
    }

    for (std::size_t m = 0; m < molecules.size(); ++m)
        for (const Mol2Molecule::Bond& bond : molecules[m].bonds)
            builder.addBond(static_cast<ICCore::AtomIndex>(offsets[m] + bond.atom1),
                            static_cast<ICCore::AtomIndex>(offsets[m] + bond.atom2), bond.order);

    ICCore::Record record;
    record.topology = pipeline != nullptr ? builder.build(*pipeline, &conformation, options) : builder.build();
    record.conformation = std::move(conformation);
    return record;
}

Mol2Source::Mol2Source(const std::string& path, std::shared_ptr<const ICCore::PerceptionPipeline> pipeline,
                       ICCore::PerceptionOptions options, ICCore::Diagnostics* diagnostics)
    : reader_(path), path_(path), diagnostics_(diagnostics), pipeline_(std::move(pipeline)), options_(options)
{
}

bool Mol2Source::next(ICCore::Record& record)
{
    while (true)
    {
        Mol2Record mol2;
        if (!reader_.next(mol2)) return false;
        const Mol2Molecule molecule = applyLegacyConventions(std::move(mol2), diagnostics_);
        if (molecule.atoms.empty()) continue;
        record = buildRecord({&molecule, 1}, {path_, numRecords_, molecule.name}, pipeline_.get(), options_);
        ++numRecords_;
        return true;
    }
}

ICCore::Record readMol2Receptor(const std::string& path, const ICCore::PerceptionPipeline* pipeline,
                                const ICCore::PerceptionOptions& options, ICCore::Diagnostics* diagnostics)
{
    Mol2Reader reader(path);
    std::vector<Mol2Molecule> molecules;
    for (Mol2Record mol2; reader.next(mol2); mol2 = Mol2Record{})
    {
        Mol2Molecule molecule = applyLegacyConventions(std::move(mol2), diagnostics);
        if (!molecule.atoms.empty()) molecules.push_back(std::move(molecule));
    }

    const std::string name = molecules.empty() ? std::string() : molecules.front().name;
    return buildRecord(molecules, {path, 0, name}, pipeline, options);
}

}
