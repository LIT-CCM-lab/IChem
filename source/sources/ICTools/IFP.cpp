#include "headers/ICTools/switch.h"
#include "headers/ICCore/error.h"
#include "headers/ICIFP/calculator.h"
#include "headers/ICIFP/ensemble.h"
#include "headers/ICIFP/options.h"
#include "headers/ICMole/molecule.h"

using namespace std;
using namespace ICIFP;

namespace {

// 3 argument mode: protein, ligand, ligand_ref
void processReferenceMode(const std::string& proteinFile, const std::string& ligandFile,
                          const std::string& refLigandFile, const IFPOptions& options) {

    const ReceptorFile receptor(proteinFile, options);

    std::vector<IFPEntry> docked;
    for (const LigandIFP& ligand : receptor.fingerprints(ligandFile))
        docked.push_back(IFPEntry{ligand.name, receptor.definition(), ligand.result.bits});

    std::vector<IFPEntry> refs;
    for (const LigandIFP& ligand : receptor.fingerprints(refLigandFile))
        refs.push_back(IFPEntry{ligand.name, receptor.definition(), ligand.result.bits});

    // Print all IFPs
    for (const auto& d : docked) {
        cout << d.name << '\t' << d.residues << '\n'
             << d.name << '\t' << d.bits     << '\n';
    }
    for (const auto& r : refs) {
        cout << r.name << '\t' << r.residues << '\n'
             << r.name << '\t' << r.bits     << '\n';
    }

    // Similarities docked vs ref
    for (const auto& d : docked) {
        for (const auto& r : refs) {
            cout << d.name << '\t'
                 << r.name << '\t'
                 << tanimoto(d.bits, r.bits) << '\n';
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
        cout << entry.name << '\t' << entry.residues << '\n'
             << entry.name << '\t' << entry.bits << '\n';
    }
    for (const auto& entry : refEntries) {
        cout << entry.name << '\t' << entry.residues << '\n'
             << entry.name << '\t' << entry.bits << '\n';
    }

    for (std::size_t i = 0; i < numDocked; ++i) {
        const auto& docked = dockedEntries[i];

        for (std::size_t j = 0; j < numRef; ++j) {
            const auto& ref = refEntries[j];

            if (docked.residues.size() != ref.residues.size()) {
                throw ICCore::Error(9020105, "IChem::IFP", "Cannot compare fingerprints with different sizes in 4-argument mode");
            }

            cout << docked.name << '\t'
                 << ref.name    << '\t'
                 << tanimoto(ref.bits, docked.bits) << '\n';
        }
    }
}

// The IFP command: ensemble mode or Tanimoto forms
void runIFP(const std::vector<std::string> &Input_Values, const OptionMap &Opt_Values) {
    const std::size_t inputSize = Input_Values.size();

    // Ensemble mode: -r / -l lists, or the protein + ligand form
    const bool ensemble = isEnsembleForm(Input_Values) || inputSize == 2;

    if (!ensemble && (inputSize < 2 || inputSize > 4)) {
        throw ICCore::Error(9020101, "IChem::IFP", "Number of parameters must be 2, 3 or 4, or use the -r / -l lists");
    }

    IFPOptions options = parseIFPOptions(Opt_Values);
    // --oldAro is a global option of the command line
    options.aromaticity = ICMole::Molecule::getAromaticityMode() == ICMole::AromaticityMode::BOND_COUNT
                        ? ICCore::AromaticityModel::BOND_COUNT : ICCore::AromaticityModel::SP2_PLANAR;

    if (!ensemble && options.pairingGiven) {
        throw ICCore::Error(9020101, "IChem::IFP", "Option -multi is only used with the -r / -l lists or the protein + ligand form");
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
    catch (ICCore::Error& e) {
        e.addTrace("IChem::IFP");
        throw;
    }
}

} // anonymous namespace


void IChemSwitch::helpIFP() const {
    cout
        << "IFP - Interaction FingerPrint\n"
        << "Usage: IChem [options] IFP -r receptor.mol2... -l ligand.mol2... [-o directory]\n"
        << "       IChem [options] IFP protein ligand   (same as -r protein -l ligand)\n"
        << "       IChem [options] IFP protein ligand ligand_ref\n"
        << "       IChem [options] IFP protein1 ligand1 protein2 ligand2\n"
        << "\n"
        << "Note:\n"
        << "  * All options must appear before the keyword IFP; the -r, -l and -o\n"
        << "    lists come after it\n"
        << "  * Distance thresholds accept at most 3 decimals\n"
        << "\n"
        << "Receptors and ligands (-r / -l):\n"
        << "  * Each receptor file is one structure (all its records form the receptor),\n"
        << "    each ligand record is one conformation (pose)\n"
        << "  * Structures of the same receptor, or poses of the same ligand, are detected\n"
        << "    by their topology (same atoms, order, names, types, residues, bonds): they\n"
        << "    share the perception of the first one and differ by their coordinates only\n"
        << "  * -multi cross   Default: every receptor conformation with every ligand\n"
        << "                   conformation (1v1, 1vall or allvall from the inputs)\n"
        << "  * -multi paired  i-th receptor structure with i-th ligand conformation\n"
        << "  * -threads N     Pairs computed by N threads (default 1, 0: all cores);\n"
        << "                   the output does not depend on N\n"
        << "  * Nothing is printed: two files per complex (receptor r, ligand l) are\n"
        << "    written in the -o directory (default: current directory):\n"
        << "      IFP_R<r>_L<l>.txt   conformations, IFP definition, unique interactions,\n"
        << "                          distance and angle per (i, j) conformation pair\n"
        << "      IFP_R<r>_L<l>.bits  one line per pair: i <TAB> j <TAB> bitstring\n"
        << "    All the files of a run share the same IFP residue definition\n"
        << "  * The protein ligand_ref and 4-file forms print Tanimoto results as before\n"
        << "\n"
        << "Fingerprint formats:\n"
        << "  --old        Legacy 7 bit format: [basic]\n"
        << "  Default      11 bit format: [basic][pi-cation][metal][weakh]\n"
        << "  --all, --xbond\n"
        << "               13 bit format: [basic][pi-cation][metal][weakh][halogen]\n"
        << "               Structure always kept (unused bits = 0)\n"
        << "\n"
        << "Main Options: (One at a time)\n"
        << "  --all        Compute all interactions, halogen bonds included\n"
        << "  --basic      Compute only basic interactions (others = 0)\n"
        << "  --picat      Compute only the Pi-cation bit (others = 0)\n"
        << "  --metal      Compute only the Metal/Acceptor bit (others = 0)\n"
        << "  --weakh      Compute only Weak H-bond bits (others = 0)\n"
        << "  --xbond      Compute only the halogen bond bits (others = 0)\n"
        << "  --old        Use legacy 7 bit output\n"
        << "\n"
        << "Fused ring stacking (one ligand ring system vs one residue ring system):\n"
        << "  Default              Face/Face: one stacking between the planes of all\n"
        << "                       stacking rings of each system (Edge/Face: closest)\n"
        << "  -mergeStack closest  Keep only the shortest ring-ring stacking\n"
        << "  -mergeStack noMerge  Report every ring-ring stacking\n"
        << "\n"
        << "Interaction selection (-r / -l form):\n"
        << "  Default      Hydrophobic contacts selected as before (closest atom of each\n"
        << "               residue per ligand atom, contacts closer than 1 A merged)\n"
        << "  --raw        Every interaction found: no hydrophobic selection, no\n"
        << "               hydrophobic merging, no stacking merge (unless -mergeStack)\n"
        << "  --newH       Receptor hydrophobic atoms need more than 50% hydrophobic\n"
        << "               heavy atoms within 4.5 A\n"
        << "\n"
        << "Aromaticity (global option):\n"
        << "  --oldAro     Legacy ring perception (ring double/aromatic bond count)\n"
        << "               Default: aromatic if all ring atoms sp2 AND ring planar\n"
        << "\n"
        << "Halogen bonds (--all, --xbond; halogen on either partner):\n"
        << "  Halogen_Bond Cl, Br or I bonded to one atom R, and an N, O or S acceptor A\n"
        << "               (H-bond acceptor, or S with at most two neighbours): angle\n"
        << "               R-X...A, and X...A-Y for every heavy neighbour Y of A\n"
        << "  Halogen_Pi   The same halogen and an aromatic ring centre: angle R-X...centre\n"
        << "\n"
        << "Thresholds (maximum distances):\n"
        << "  -D_Hb    N (3.5)   Hbond\n"
        << "  -D_Hyd   N (4.5)   Hydrophobic\n"
        << "  -D_Io    N (4.0)   Ionic\n"
        << "  -D_Me    N (2.8)   Metal/Acceptor\n"
        << "  -D_Ar    N (5.5)   Aromatic\n"
        << "  -D_Pic   N (5.0)   Pi-Cation\n"
        << "  -D_WHb   N (3.5)   Weak Hbond\n"
        << "  -D_Xb    N (4.0)   Halogen bond (halogen-acceptor)\n"
        << "  -D_Xpi   N (4.0)   Halogen-pi (halogen-ring centre)\n"
        << "\n"
        << "Thresholds (minimum distances):\n"
        << "  -d_Hb    N (2.3)\n"
        << "  -d_Hyd   N (3.2)\n"
        << "  -d_Io    N (2.3)\n"
        << "  -d_Me    N (1.8)\n"
        << "  -d_Ar    N (3.2)\n"
        << "  -d_Pic   N (2.3)\n"
        << "  -d_WHb   N (2.3)\n"
        << "  -d_Xb    N (2.3)\n"
        << "  -d_Xpi   N (2.3)\n"
        << "\n"
        << "Angles (degrees):\n"
        << "  -a_H     N (180°)   Hbond angle\n"
        << "  -at_H    N (60°)    Hbond tolerance\n"
        << "  -a_ArFF  N (180°)   Aromatic Face-to-Face\n"
        << "  -at_ArFF N (30°)    FF tolerance\n"
        << "  -a_ArEF  N (90°)    Aromatic Edge-to-Face\n"
        << "  -at_ArEF N (60°)    EF tolerance\n"
        << "  -a_Pic   N (180°)   Pi-Cation angle\n"
        << "  -at_Pic  N (30°)    Pi-Cation tolerance\n"
        << "  -a_Xd    N (165°)   Halogen angle R-X...A (halogen bond and halogen-pi)\n"
        << "  -at_Xd   N (30°)    R-X...A tolerance\n"
        << "  -a_Xa    N (120°)   Halogen bond angle X...A-Y at the acceptor\n"
        << "  -at_Xa   N (30°)    X...A-Y tolerance\n"
        << "\n"
        << "Examples:\n"
        << "  IChem --all IFP -r conf1.mol2 conf2.mol2 -l poses_lig1.mol2 poses_lig2.mol2 -o ifp\n"
        << "  IChem --all -multi paired IFP -r conf1.mol2 conf2.mol2 -l poses.mol2\n"
        << "  IChem --old IFP protein.mol2 ligand.mol2\n"
        << "  IChem --weakh IFP protein.mol2 ligand.mol2 ligand_ref.mol2\n"
        << "  IChem --xbond -at_Xa 40 IFP protein.mol2 ligand.mol2\n"
        << "  IChem -d_Hyd 3.34 -D_Hyd 4.81 --basic IFP protein1.mol2 ligand1.mol2 protein2.mol2 ligand2.mol2\n"
        << "\n"
        << "---------------------------------------------------------------------------\n\n";
}

void IChemSwitch::IFP() const {
    runIFP(Input_Values, Opt_Values);
}
