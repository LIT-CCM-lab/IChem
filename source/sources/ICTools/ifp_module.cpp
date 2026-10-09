#include "headers/ICTools/ifp_module.hpp"
#include "headers/ICCalcs/interaction.h"
#include "headers/ICMole/similarity.h"
#include "headers/ICTools/ifp_core.hpp"
#include "headers/ICTools/ifp_engine.hpp"
#include "headers/ICTools/ifp_ensemble.hpp"
#include "ichemo.h"

using namespace std;
using namespace ICMole;
using namespace IFPInternal;

namespace {

// 3 argument mode: protein, ligand, ligand_ref
void processReferenceMode(const std::string& proteinFile, const std::string& ligandFile,
                          const std::string& refLigandFile, const IFPOptions& options) {

    const ReceptorFile receptor(proteinFile, options);

    std::vector<IFPEntry> docked;
    for (const LigandIFP& ligand : receptor.fingerprints(ligandFile))
        docked.push_back(IFPEntry{ligand.name, ligand.result.fp, receptor.definition()});

    std::vector<IFPEntry> refs;
    for (const LigandIFP& ligand : receptor.fingerprints(refLigandFile))
        refs.push_back(IFPEntry{ligand.name, ligand.result.fp, receptor.definition()});

    // Print all IFPs
    for (const auto& d : docked) {
        cout << d.name << '\t' << d.fpString      << '\n'
                << d.name << '\t' << d.fp.toString() << '\n';
    }
    for (const auto& r : refs) {
        cout << r.name << '\t' << r.fpString      << '\n'
                << r.name << '\t' << r.fp.toString() << '\n';
    }

    // Similarities docked vs ref
    Similarity sims(false);
    for (const auto& d : docked) {
        sims.setRef(d.fp);
        for (const auto& r : refs) {
            sims.setComp(r.fp);
            cout << d.name << '\t'
                 << r.name << '\t'
                 << sims.Tanimoto() << '\n';
        }
    }
}

// 4 argument mode: (protein1, ligand1) vs (protein2, ligand2)
void processFourArgMode(const std::string& protein1File, const std::string& ligand1File, const std::string& protein2File, const std::string& ligand2File, const IFPOptions& options) {
    
    std::vector<IFPEntry> dockedEntries = computeIFPsFromFiles(protein1File, ligand1File, options);
    std::vector<IFPEntry> refEntries = computeIFPsFromFiles(protein2File, ligand2File, options);

    const std::size_t numDocked = dockedEntries.size();
    const std::size_t numRef = refEntries.size();

    for (const auto& entry : dockedEntries) {
        cout << entry.name << '\t' << entry.fpString << '\n'
             << entry.name << '\t' << entry.fp.toString() << '\n';
    }
    for (const auto& entry : refEntries) {
        cout << entry.name << '\t' << entry.fpString << '\n'
             << entry.name << '\t' << entry.fp.toString() << '\n';
    }

    Similarity sims(false);

    for (std::size_t i = 0; i < numDocked; ++i) {
        const auto& docked = dockedEntries[i];

        for (std::size_t j = 0; j < numRef; ++j) {
            const auto& ref = refEntries[j];

            if (docked.fpString.size() != ref.fpString.size()) {
                throw MoleExcept(9020105, "IChem::IFP", "Cannot compare fingerprints with different sizes in 4-argument mode");
            }

            sims.setRef(ref.fp);
            sims.setComp(docked.fp);

            cout << docked.name << '\t'
                 << ref.name    << '\t'
                 << sims.Tanimoto() << '\n';
        }
    }
}

} // anonymous namespace

namespace IFPModule {

void runIFP(const std::vector<std::string> &Input_Values, const OptionMap &Opt_Values) {
    const std::size_t inputSize = Input_Values.size();

    // Ensemble mode: -r / -l lists, or the protein + ligand form
    const bool ensemble = isEnsembleForm(Input_Values) || inputSize == 2;

    if (!ensemble && (inputSize < 2 || inputSize > 4)) {
        throw MoleExcept(9020101, "IChem::IFP", "Number of parameters must be 2, 3 or 4, or use the -r / -l lists");
    }

    IFPOptions options = parseIFPOptions(Opt_Values);
    // --oldAro is a global option of the command line
    options.aromaticity = Molecule::getAromaticityMode() == AromaticityMode::BOND_COUNT
                        ? ICCore::AromaticityModel::BOND_COUNT : ICCore::AromaticityModel::SP2_PLANAR;

    if (!ensemble && options.pairingGiven) {
        throw MoleExcept(9020101, "IChem::IFP", "Option -multi is only used with the -r / -l lists or the protein + ligand form");
    }

    try {
        if (ensemble) {
            const EnsembleInputs inputs = isEnsembleForm(Input_Values)
                ? parseEnsembleInputs(Input_Values)
                : EnsembleInputs{{Input_Values[0]}, {Input_Values[1]}, "."};
            runEnsembleIFP(inputs, options);
            return;
        }

        // 4 argument mode: protein1 ligand1 protein2 ligand2
        if (inputSize == 4) {
            const std::string& protein1File = Input_Values[0];
            const std::string& ligand1File  = Input_Values[1];
            const std::string& protein2File = Input_Values[2];
            const std::string& ligand2File  = Input_Values[3];

            processFourArgMode(protein1File, ligand1File, protein2File, ligand2File, options);
            return;
        }

        // 3 argument mode: protein ligand ligand_ref
        processReferenceMode(Input_Values[0], Input_Values[1], Input_Values[2], options);
    }
    catch (MoleExcept& e) {
        e.addTrace("IChem::IFP");
        throw;
    }
}

} // namespace IFPModule
