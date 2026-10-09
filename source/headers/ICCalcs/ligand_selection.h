#ifndef LIGAND_SELECTION_H
#define LIGAND_SELECTION_H

#include <string>

#include "headers/ICMole/complex.h"

/**
 * @brief Selects the ligands of a complex converted from a PDB entry
 * (pdbconv): binding sites, druggability of their VolSite cavities, and the
 * MOL2 files of the selected ligands, sites and cavities.
 * (Formerly ICMole::Complex::selectLigand.)
 */
void selectLigand(ICMole::Complex& complex, const std::string& PDB_DIR, const ICMole::ResiduList& failedRes,
                  const ICMole::AtomList& failedAtm, const std::string& verbose = "", const bool& wUnDrugg = false);

#endif // LIGAND_SELECTION_H
