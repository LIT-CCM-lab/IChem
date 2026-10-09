#include "headers/ICIO/mol2_source.h"

#include <string_view>
#include <utility>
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

/** @brief Warnings of the perception of a record, passed on and kept to be given again */
class Mol2Source::Recorder final : public ICCore::Diagnostics
{
public:
    explicit Recorder(ICCore::Diagnostics* sink) : sink_(sink) {}

    void warning(std::string_view origin, const std::string& message) override
    {
        warnings_.emplace_back(origin, message);
        if (sink_ != nullptr) sink_->warning(origin, message);
    }

    void clear() { warnings_.clear(); }

    void repeat() const
    {
        if (sink_ == nullptr) return;
        for (const auto& [origin, message] : warnings_) sink_->warning(origin, message);
    }

private:
    ICCore::Diagnostics*                             sink_;
    std::vector<std::pair<std::string, std::string>> warnings_;
};

namespace
{

/** @brief Same molecule but for the positions and the name: same topology */
bool sameStructure(const Mol2Molecule& a, const Mol2Molecule& b)
{
    if (a.chains != b.chains || a.residues.size() != b.residues.size() || a.atoms.size() != b.atoms.size()
        || a.bonds.size() != b.bonds.size())
        return false;
    for (std::size_t r = 0; r < a.residues.size(); ++r)
        if (a.residues[r].name != b.residues[r].name || a.residues[r].number != b.residues[r].number
            || a.residues[r].chain != b.residues[r].chain)
            return false;
    for (std::size_t i = 0; i < a.atoms.size(); ++i)
    {
        const Mol2Molecule::Atom& x = a.atoms[i];
        const Mol2Molecule::Atom& y = b.atoms[i];
        if (x.name != y.name || x.type != y.type || x.atomicNumber != y.atomicNumber || x.serial != y.serial
            || !(x.charge == y.charge) || x.residue != y.residue)
            return false;
    }
    for (std::size_t k = 0; k < a.bonds.size(); ++k)
        if (a.bonds[k].atom1 != b.bonds[k].atom1 || a.bonds[k].atom2 != b.bonds[k].atom2
            || a.bonds[k].order != b.bonds[k].order)
            return false;
    return true;
}

}

Mol2Source::Mol2Source(const std::string& path, std::shared_ptr<const ICCore::PerceptionPipeline> pipeline,
                       ICCore::PerceptionOptions options, ICCore::Diagnostics* diagnostics)
    : reader_(path), path_(path), diagnostics_(diagnostics), pipeline_(std::move(pipeline)), options_(options)
{
}

Mol2Source::Mol2Source(const std::string& path, const PipelineFactory& factory, ICCore::PerceptionOptions options,
                       ICCore::Diagnostics* diagnostics)
    : reader_(path), path_(path), diagnostics_(diagnostics), recorder_(std::make_unique<Recorder>(diagnostics)),
      pipeline_(factory(recorder_.get())), options_(options)
{
}

Mol2Source::~Mol2Source() = default;

bool Mol2Source::next(ICCore::Record& record)
{
    while (true)
    {
        Mol2Record mol2;
        if (!reader_.next(mol2)) return false;
        Mol2Molecule molecule = applyLegacyConventions(std::move(mol2), diagnostics_);
        if (molecule.atoms.empty()) continue;
        ICCore::ConformationInfo info{path_, numRecords_, molecule.name};

        // Another conformation of the previous structure
        if (recorder_ && previousTopology_ && sameStructure(molecule, previous_))
        {
            ICCore::Conformation conformation(molecule.atoms.size(), std::move(info));
            for (ICCore::AtomIndex a = 0; a < molecule.atoms.size(); ++a)
                conformation.setPosition(a, molecule.atoms[a].position);
            if (pipeline_ == nullptr || pipeline_->validFor(*previousTopology_, conformation, options_))
            {
                recorder_->repeat();
                record.topology     = previousTopology_;
                record.conformation = std::move(conformation);
                ++numRecords_;
                return true;
            }
            info = conformation.info();
        }

        if (recorder_) recorder_->clear();
        record = buildRecord({&molecule, 1}, std::move(info), pipeline_.get(), options_);
        ++numRecords_;
        if (recorder_)
        {
            previous_         = std::move(molecule);
            previousTopology_ = record.topology;
        }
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
