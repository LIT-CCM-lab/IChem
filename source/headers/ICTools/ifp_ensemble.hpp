#ifndef IFP_ENSEMBLE_HPP
#define IFP_ENSEMBLE_HPP

#include <string>
#include <vector>

#include "headers/ICTools/ifp_engine.hpp"

namespace IFPInternal {

// Inputs and output of the ensemble mode:
// IChem [options] IFP -r receptor.mol2... -l ligand.mol2... [-o directory]
struct EnsembleInputs {
    std::vector<std::string> receptorFiles; // one structure per file (all its records)
    std::vector<std::string> ligandFiles;   // one conformation per record
    std::string outputDir = ".";
};

// Parse the -r / -l / -o lists given after the IFP keyword
EnsembleInputs parseEnsembleInputs(const std::vector<std::string>& inputValues);

// True when the inputs after the IFP keyword use the -r / -l / -o lists
bool isEnsembleForm(const std::vector<std::string>& inputValues);

// IFP of the receptor x ligand conformation pairs (options.pairing). Identical
// receptor (or ligand) topologies are merged into one entity whose
// conformations share the perception of the first one. Two files are written
// per complex (receptor entity r, ligand entity l) in inputs.outputDir:
//   IFP_R<r>_L<l>.txt  : conformations, IFP definition, unique interactions
//                        and their distance / angle per (i, j) pair
//   IFP_R<r>_L<l>.bits : one "i <TAB> j <TAB> bitstring" line per pair
void runEnsembleIFP(const EnsembleInputs& inputs, const IFPOptions& options);

} // namespace IFPInternal

#endif // IFP_ENSEMBLE_HPP
