#include <iostream>
#include <iomanip>
#include <cmath>
#include <cstdlib>
#include <map>
#include <numeric>
#include <algorithm>
#include <tuple>
#include <unordered_map>
#include "headers/ICCalcs/interaction.h"
#include "headers/ICMole/complex.h"
#include "headers/ICMole/box.h"
#include "headers/ICMole/cycle.h"
#include "headers/ICCalcs/volsite.h"
#include "headers/ICPars/molereader.h"

using ICCore::NeighborSearch;

using namespace std;
using namespace ICMole;

namespace {

// Stable ordering keys (load order) used instead of object addresses: the
// address order of separately allocated residues / cycles depends on the heap
// layout, which made the interaction order and numbering change with e.g. the
// number of command-line options.
size_t moleculeRank(const Complex& complex, const Molecule* mol)
{
    size_t rank = 0;
    for (ItCMole it = complex.firstMole(); it != complex.lastMole(); ++it, ++rank)
        if (*it == mol) break;
    return rank;
}

// (molecule load order, residue creation index in its molecule)
std::pair<size_t, int> residueRank(const Complex& complex, const Residu* res)
{
    return {moleculeRank(complex, res->getParent()), res->getNum()};
}

// Angle between a ring normal and a direction: the sign of a ring normal is
// arbitrary, so an angle and its supplement (pi - angle) describe the same
// geometry and both are tested against the window median +/- tolerance
bool normalAngleWithin(double angle, double median, double tolerance, bool inclusive)
{
    const auto within = [&](double a) {
        return inclusive ? (a >= median - tolerance && a <= median + tolerance)
                         : (a >  median - tolerance && a <  median + tolerance);
    };
    return within(angle) || within(M_PI - angle);
}

// (molecule load order, position in the molecule cycle list)
std::pair<size_t, size_t> cycleRank(const Complex& complex, Cycle* cycle)
{
    const Molecule& mol = cycle->getCenter().getParent();
    size_t pos = 0;
    for (ItCCycle it = mol.firstCycle(); it != mol.lastCycle(); ++it, ++pos)
        if (*it == cycle) break;
    return {moleculeRank(complex, &mol), pos};
}

} // namespace


double *Interactions::path_dist;
unsigned int Interactions::path_dist_size;
unsigned int Interactions::size_triplets;
bool Interactions::Load_triplet=false;
int Interactions::vect_list[1000][1000];

const Coords& InterPoint::protPoint() const { return stackMerged ? protCentroid : Prot_Ref->fixpos; }
const Coords& InterPoint::ligPoint()  const { return stackMerged ? ligCentroid  : Lig_Ref->fixpos; }


Interactions::Interactions(ICMole::Complex &cp)
    :complex(cp) 
{
    
    Molecule* protein = cp.getMole(MoleType::PROTEIN);
    
    if (protein == nullptr)
        throw MoleExcept(3020101, "Interactions::Interactions", "No protein found in complex");

    for(short i = 0; i < NB_INTTYPE; ++i) {
        wInterType[i] = true;
    }
} 


void Interactions::addInteraction(InterResults& interResult, Atom& atomP, Atom& atomL, double dist, int& NInter, double* angle, unsigned int interactionType) const {

    double ang = angle ? *angle : -100000.0; // <optional> C++17 library

    interResult.listInters.emplace_back(NInter++, &atomP, &atomL, (atomL.fixpos + atomP.fixpos) / 2, interactionType, dist, ang);
    
    switch (interactionType) {
        case InterType::HBOND_PROT:
            interResult.N++;
            break;
        case InterType::HBOND_LIG:
            interResult.O++;
            break;
        case InterType::METAL:
            interResult.Zn++;
            break;
        case InterType::HYDROPHOBIC:
            interResult.CA++; 
            break;
        case InterType::ARFACEFACE:
        case InterType::AREDGEFACE:
            interResult.CZ++; 
            break;
        case InterType::IONIC_PROT:
            interResult.NZ++; 
            break;
        case InterType::IONIC_LIG:
            interResult.OD1++; 
            break;
        default: break;
    }
}

// ╔══════════════════════════════════════════════════════════════════════════════════════════════════════╗
// ║                              INTERACTION DETECTION PIPELINE                                          ║
// ╠══════════════════════════════════════════════════════════════════════════════════════════════════════╣
// ║ * Performs ligand-protein interaction detection                                                      ║
// ║ * Builds KD-tree for protein atoms, then checks distances for all ligand atoms                       ║
// ║ * Handles hydrogen and weak hydrogen bonds, hydrophobic, ionic, metal and aromatic interactions      ║
// ╚══════════════════════════════════════════════════════════════════════════════════════════════════════╝

std::shared_ptr<Interactions::ReceptorSearch> Interactions::buildReceptorSearch() const {

    auto receptor = std::make_shared<ReceptorSearch>();
    std::vector<std::array<double,3>> proteinPoints;

    // Helper to add an atom
    auto push = [&](Atom* a) {
        proteinPoints.push_back({ a->fixpos.x, a->fixpos.y, a->fixpos.z });
        receptor->atoms.push_back(a);
    };

    for (ItCAtom it = complex.firstAtom(); it != complex.lastAtom(); ++it) {
        Atom* a = *it;
        if (!a->isHydrogen() && a->isUsed() && a->getParent().getMoleType() == MoleType::PROTEIN)
            push(a);
    }

    // Push manually the dummy atoms
    for (auto m = complex.firstMole(MoleType::PROTEIN); m != complex.lastMole(MoleType::PROTEIN); ++m) {

        Molecule* prot = *m;
        for (auto itC = prot->firstCycle(); itC != prot->lastCycle(); ++itC) {
            Cycle* cy = *itC;
            if (!cy->isAromatic())
                continue;

            cy->getFixpos();
            Atom* ctr = &cy->getCenter();
            push(ctr);
        }
    }

    receptor->search.build(proteinPoints);
    return receptor;
}

void Interactions::prepareReceptor() {

    for (auto itM = complex.firstMole(); itM != complex.lastMole(); ++itM) {
        Molecule* mol = *itM;

        for(auto itC = mol->firstCycle(); itC != mol->lastCycle(); ++itC) {
            (*itC)->getFixpos();
        }
    }
    preparedReceptor = buildReceptorSearch();
}

void Interactions::detectInteractions(Molecule& ligand, InterResults& interResult, bool wMerge, bool oldh) const {

    double dist;
    int NInter = 0;
    double min_allowed_dist = params.dist_Arom;
    double max_allowed_dist = std::max({ params.Dist_H, params.Dist_Hyd, params.Dist_Ionic, params.Dist_Metal, params.Dist_Arom, params.Dist_PiCation, params.Dist_WHBond });


    for (auto itM = complex.firstMole(); itM != complex.lastMole(); ++itM) {
        Molecule* mol = *itM;

        for(auto itC = mol->firstCycle(); itC != mol->lastCycle(); ++itC) {
            (*itC)->getFixpos();
        }
    }

    // KD-tree on protein atoms: prepared once for several ligands, or built here
    const std::shared_ptr<const ReceptorSearch> receptor =
        preparedReceptor ? preparedReceptor : buildReceptorSearch();
    const NeighborSearch& neighborSearch   = receptor->search;
    const std::vector<Atom*>& proteinAtoms = receptor->atoms;

    // Prepare ligand points    
    std::vector<std::array<double,3>> ligandPoints;
    std::vector<Atom*> ligandAtoms;

    for (ItCAtom itA = ligand.firstAtom(); itA != ligand.lastAtom(); ++itA) {
        Atom* a = *itA;
        if (a->isUsed() && !a->isHydrogen() && a->getName() != "DuCy") {
            ligandPoints.push_back({ a->fixpos.x, a->fixpos.y, a->fixpos.z });
            ligandAtoms.push_back(a);
        }
    }

    // Query all ligand points at once
    auto pairs = neighborSearch.query(ligandPoints, max_allowed_dist);

    // Sort by ligand_idx so that contacts of the same ligand atom
    // are consecutive so we can clear hydlist at each change
    // Canonical order: (ligand atom, receptor point), a total order independent
    // of the KD-tree traversal. Otherwise the receptor points of a ligand atom
    // stay in traversal order, which the ints triplets and grim depend on.
    if (canonicalOrder) {
        std::sort(pairs.begin(), pairs.end(), [](const NeighborSearch::Contact& a, const NeighborSearch::Contact& b) {
            return a.ligand_idx != b.ligand_idx ? a.ligand_idx < b.ligand_idx : a.protein_idx < b.protein_idx;
        });
    }
    else {
        std::sort(pairs.begin(), pairs.end(), [](const NeighborSearch::Contact& a, const NeighborSearch::Contact& b) {
            return a.ligand_idx < b.ligand_idx;
        });
    }

    // Helper to clear hydrophobic list, in residue load order (hydlist is keyed
    // and thus iterated by residue address)
    auto flushHydList = [&](std::map<Residu*,resbest>& hydlist) {
        std::vector<std::pair<std::pair<size_t, int>, const resbest*> > ordered;
        ordered.reserve(hydlist.size());
        for (const auto& [res, rb] : hydlist)
            ordered.emplace_back(residueRank(complex, res), &rb);
        std::sort(ordered.begin(), ordered.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });

        for (const auto& entry : ordered) {
            const resbest& rb = *entry.second;
            if (!rb.atmP || !rb.atmL) 
                continue;
            if (rb.atmL->getResidu()->getIdentifier() == rb.atmP->getResidu()->getIdentifier())
                continue;

            addInteraction(interResult, *rb.atmP, *rb.atmL, rb.dist, NInter, nullptr, InterType::HYDROPHOBIC);
        }
        hydlist.clear();
    };

    std::map<Residu*,resbest> hydlist;
    int currentLigand = -1;


    for (const auto& pair : pairs) {
        // We can the new ligand atom we flush previous hydlist
        if (pair.ligand_idx != currentLigand) {
            flushHydList(hydlist);
            currentLigand = pair.ligand_idx;
        }

        Atom& atomL = *ligandAtoms [pair.ligand_idx];
        Atom& atomP = *proteinAtoms[pair.protein_idx];
        dist = std::sqrt(pair.distance_squared);

        if (&atomP.getParent() == &ligand || !atomP.isUsed() || atomP.isHydrogen())
            continue;
        if (dist > max_allowed_dist)
            continue;

        // All interactions check
        checkMetalNitrogenSulfonamideCase(atomL, atomP, dist, interResult, NInter);
        checkMetalInteractions(atomL, atomP, dist, interResult, NInter);

        if (atomL.props.isAcceptor()) {
            checkHydrogenBondLigandAcceptor(atomL, atomP, dist, interResult, NInter);
            checkWeakHydrogenBondLigandAcceptor(atomL, atomP, dist, interResult, NInter);
        }
        checkWeakHydrogenBondLigandWeakAcceptor(atomL, atomP, dist, interResult, NInter);

        if (atomL.props.isDonor()) {
            checkHydrogenBondLigandDonor(atomL, atomP, dist, interResult, NInter);
            checkWeakHydrogenBondLigandDonorProteinWeakAcceptor(atomL, atomP, dist, interResult, NInter);
        }
        checkWeakHydrogenBondLigandWeakDonorProteinAcceptor(atomL, atomP, dist, interResult, NInter);

        checkIonicProteinInteractions(atomL, atomP, dist, interResult, NInter);

        if (atomL.props.isCation()) {
            checkIonicLigandInteractions(atomL, atomP, dist, interResult, NInter);
            checkPiCationInteraction(atomL, atomP, dist, interResult, NInter);
        }
        
        processHydrophobicInteraction(atomL, atomP, dist, oldh, interResult, hydlist, neighborSearch, proteinAtoms);
    }

    // flush the last ligand atom’s hydrophobics
    flushHydList(hydlist);

    // Aromatic ring atom pairs, with the rings of every receptor molecule (in
    // load order; only the last one was used)
    // Canonical order: ligand rings, then every receptor ring in load order;
    // otherwise receptor molecules, then ligand rings, then their rings
    if (wInterType[InterType::HYDROPHOBIC]) {
        const std::vector<Molecule*> receptors(complex.firstMole(MoleType::PROTEIN), complex.lastMole(MoleType::PROTEIN));
        if (canonicalOrder) {
            checkAromaticHydrophobicInteractions(ligand, receptors, interResult, NInter, params.dist_Hyd, params.Dist_Hyd);
        }
        else {
            for (Molecule* receptor : receptors)
                checkAromaticHydrophobicInteractions(ligand, {receptor}, interResult, NInter, params.dist_Hyd, params.Dist_Hyd);
        }
    }

    processAromaticInteractions(ligand, neighborSearch, proteinAtoms, max_allowed_dist, interResult, wInterType, NInter, min_allowed_dist);

    if (stackMerge != StackMerge::NONE) {
        mergeStackings(ligand, interResult);
    }

    if (wMerge) {
        mergeInteractions(interResult);
    }
}

// ╔══════════════════════════════════════════════════════════════════════════╗
// ║                              INTERACTION CHECKS                          ║
// ╠══════════════════════════════════════════════════════════════════════════╣
// ║ Helper functions to identify specific molecular interactions between     ║
// ║ ligand and proteins atoms (H-bonds, ionic, metal, hydrophobic contacts,  ║
// ║ aromatic )                                                               ║
// ╚══════════════════════════════════════════════════════════════════════════╝

void Interactions::checkMetalNitrogenSulfonamideCase(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const {

    // Sulfonamide nitrogen coordinating a receptor metal (was: any receptor atom)
    if (!wInterType[InterType::METAL] || !atomP.props.isMetal())
        return;

    if (atomL.isNitrogen() && dist < params.Dist_Metal) {
        bool linkedToSulfur = false;

        for (size_t i = 0; i < atomL.getNumBond(); ++i) {

            const Atom& linkedAtom = atomL.getAtomLinked(i);
            if (linkedAtom.isSulfur()) {
                linkedToSulfur = true;
                break;
            }
        }
        if (linkedToSulfur) {
            addInteraction(interResult, atomP, atomL, dist, NInter, nullptr, InterType::METAL);
        }
    }
}

void Interactions::checkMetalInteractions(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const {
    
    if(!atomL.props.isAcceptor())
        return;

    if (!wInterType[InterType::METAL] || !atomP.props.isMetal())
        return;

    // Normal case
    if (dist <= params.Dist_Metal && dist >= params.dist_Metal) {
        addInteraction(interResult, atomP, atomL, dist, NInter, nullptr, InterType::METAL);
    }
}


void Interactions::checkHydrogenBondLigandAcceptor(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const  {
    
    if (wInterType[InterType::HBOND_PROT] && atomP.props.isDonor() && dist <= params.Dist_H && dist >= params.dist_H) {
        
        for (size_t i = 0; i < atomP.getNumBond(); ++i) {
            const Atom& atomP2 = atomP.getAtomLinked(i);
            double angle = atomP2.fixpos.calcAngle(atomP.fixpos, atomL.fixpos);

            if (!atomP2.isHydrogen()) 
                continue;
                
            if (angle <= params.Angl_H - params.AngT_H || angle >= params.Angl_H + params.AngT_H) 
                continue;

            addInteraction(interResult, atomP, atomL, dist, NInter, &angle, InterType::HBOND_PROT);
        }
    }
}

void Interactions::checkHydrogenBondLigandDonor(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const {
    
    if (wInterType[InterType::HBOND_LIG] && atomP.props.isAcceptor() && dist <= params.Dist_H && dist >= params.dist_H) {
        for (size_t i=0; i < atomL.getNumBond(); ++i) {

            const Atom &atomL2 = atomL.getAtomLinked(i);
            if (!atomL2.isHydrogen())     
                continue;

            double angle = atomL2.fixpos.calcAngle(atomP.fixpos, atomL.fixpos);

            if (angle <= params.Angl_H - params.AngT_H || angle >= params.Angl_H + params.AngT_H)  
                continue;
            
            addInteraction(interResult, atomP, atomL, dist, NInter, &angle, InterType::HBOND_LIG);
        }
    }
}

void Interactions::checkWeakHydrogenBondLigandAcceptor(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const {
    
    if (!wInterType[InterType::WHBOND_PROT])
        return;

    if (!atomP.props.isweakDonor())
        return;

    if (dist < params.dist_WHBond || dist > params.Dist_WHBond)
        return;

    for (size_t i = 0; i < atomP.getNumBond(); ++i) {
        const Atom& atomP2 = atomP.getAtomLinked(i);
        double angle = atomP2.fixpos.calcAngle(atomP.fixpos, atomL.fixpos);

        if (!atomP2.isHydrogen())
            continue;

        if (angle <= params.Angl_WHBond - params.AngT_WHBond || angle >= params.Angl_WHBond + params.AngT_WHBond)
            continue;

        addInteraction(interResult, atomP, atomL, dist, NInter, &angle, InterType::WHBOND_PROT);
    }
}

void Interactions::checkWeakHydrogenBondLigandWeakAcceptor(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const {
    
    if (!atomL.props.isweakAcceptor())
        return;
    if (!wInterType[InterType::WHBOND_PROT])
        return;
    if (!(atomP.props.isweakDonor() || atomP.props.isDonor()))
        return;
    if (dist < params.dist_WHBond || dist > params.Dist_WHBond)
        return;

    for (size_t i = 0; i < atomP.getNumBond(); ++i) {
        const Atom& atomP2 = atomP.getAtomLinked(i);
        double angle = atomP2.fixpos.calcAngle(atomP.fixpos, atomL.fixpos);

        if (!atomP2.isHydrogen())
            continue;

        if (angle <= params.Angl_WHBond - params.AngT_WHBond ||
            angle >= params.Angl_WHBond + params.AngT_WHBond)
            continue;

        addInteraction(interResult, atomP, atomL, dist, NInter, &angle, InterType::WHBOND_PROT);
    }
}

void Interactions::checkWeakHydrogenBondLigandDonorProteinWeakAcceptor(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const {
    
    if (!wInterType[InterType::WHBOND_LIG])
        return;
    if (!atomP.props.isweakAcceptor())
        return;
    if (dist < params.dist_WHBond || dist > params.Dist_WHBond)
        return;

    for (size_t i = 0; i < atomL.getNumBond(); ++i) {
        const Atom& atomL2 = atomL.getAtomLinked(i);
        double angle = atomL2.fixpos.calcAngle(atomP.fixpos, atomL.fixpos);

        if (!atomL2.isHydrogen())
            continue;

        if (angle <= params.Angl_WHBond - params.AngT_WHBond || angle >= params.Angl_WHBond + params.AngT_WHBond)
            continue;

        addInteraction(interResult, atomP, atomL, dist, NInter, &angle, InterType::WHBOND_LIG);
    }
}

void Interactions::checkWeakHydrogenBondLigandWeakDonorProteinAcceptor(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const {
    
    if (!atomL.props.isweakDonor())
        return;
    if (!wInterType[InterType::WHBOND_LIG])
        return;
    if (!(atomP.props.isAcceptor() || atomP.props.isweakAcceptor()))
        return;
    if (dist < params.dist_WHBond || dist > params.Dist_WHBond)
        return;

    for (size_t i = 0; i < atomL.getNumBond(); ++i) {
        const Atom& atomL2 = atomL.getAtomLinked(i);
        double angle = atomL2.fixpos.calcAngle(atomP.fixpos, atomL.fixpos);

        if (!atomL2.isHydrogen())
            continue;

        if (angle <= params.Angl_WHBond - params.AngT_WHBond || angle >= params.Angl_WHBond + params.AngT_WHBond)
            continue;

        addInteraction(interResult, atomP, atomL, dist, NInter, &angle, InterType::WHBOND_LIG);
    }
}

void Interactions::checkIonicProteinInteractions(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const {

    if (!wInterType[InterType::IONIC_PROT])
        return;
    if (!atomL.props.isAnion())
        return;
    if (!atomP.props.isCation() || atomP.props.isMetal())
        return;
    if (dist > params.Dist_Ionic || dist < params.dist_Ionic)
        return;
    
    addInteraction(interResult, atomP, atomL, dist, NInter, nullptr, InterType::IONIC_PROT);
}

void Interactions::checkIonicLigandInteractions(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const {
    
    if (!wInterType[InterType::IONIC_LIG])
        return;
    if (!atomP.props.isAnion())
        return;
    if (dist > params.Dist_Ionic || dist < params.dist_Ionic)
        return;

    addInteraction(interResult, atomP, atomL, dist, NInter, nullptr, InterType::IONIC_LIG);
}

void Interactions::checkPiCationInteraction(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const {

    if (!wInterType[InterType::PICATION]) 
        return;
    if (atomP.getName() != "DuAr") 
        return;
    if (dist < params.dist_PiCation || dist > params.Dist_PiCation) 
        return;

    Cycle* cycleP = atomP.getParent().getCycleFromCenter(&atomP);
    if (cycleP == nullptr) 
        return;

    cycleP->calcVector();

    // Cation on either side of the receptor ring (only one side was accepted)
    double angle = cycleP->getCenter().fixpos.calcAngle(cycleP->getNormVector(), atomL.fixpos);
    if (!normalAngleWithin(angle, params.Angl_PiCation, params.AngT_PiCation, false))
        return;

    addInteraction(interResult, cycleP->getCenter(), atomL, dist, NInter, &angle, InterType::PICATION);
}

void Interactions::checkAromaticHydrophobicInteractions(Molecule& ligand, const std::vector<Molecule*>& receptors, InterResults& interResult, int& NInter, double dist_H, double Dist_H) const {

    // Largest distance between the centre of a ring and its atoms
    auto ringRadius = [](Cycle& cycle) {
        double radius = 0.0;
        for (size_t i = 0; i < cycle.getNumAtom(); ++i)
            radius = std::max(radius, cycle.getFixpos().calcDist(cycle.getAtom(i)->fixpos));
        return radius;
    };

    for (ItCCycle ligandCycle = ligand.firstCycle(); ligandCycle != ligand.lastCycle(); ++ligandCycle) {
        Cycle& ligCycle = **ligandCycle;
        if (!ligCycle.isAromatic()) 
            continue;
        const double ligRadius = ringRadius(ligCycle);

        // Receptor rings in load order: molecules, then rings of each molecule
        for (Molecule* protein : receptors)
        for (ItCCycle proteinCycle = protein->firstCycle(); proteinCycle != protein->lastCycle(); ++proteinCycle) {
            Cycle& protCycle = **proteinCycle;
            if (!protCycle.isAromatic())
                continue;

            // No atom pair can be within Dist_H when the ring centres are
            // farther apart than Dist_H plus both ring radii
            if (ligCycle.getFixpos().calcDist(protCycle.getFixpos()) > Dist_H + ligRadius + ringRadius(protCycle))
                continue;

            for (size_t i = 0; i < ligCycle.getNumAtom(); ++i) {
                Atom& atomL = *ligCycle.getAtom(i);
                if (!atomL.props.isHydrophobic()) 
                    continue;

                for (size_t j = 0; j < protCycle.getNumAtom(); ++j) {
                    Atom& atomP = *protCycle.getAtom(j);
                    if (!atomP.props.isHydrophobic()) 
                        continue;

                    double distance = atomL.calcFixpos(atomP);
                    if (distance >= dist_H && distance <= Dist_H) {
                        addInteraction(interResult, atomP, atomL, distance, NInter, nullptr, InterType::HYDROPHOBIC);
                    }
                }
            }
        }
    }
}

void Interactions::processAromaticInteractions(Molecule& ligand, const NeighborSearch& neighborSearch, const std::vector<Atom*>& proteinAtoms, double max_allowed_dist, InterResults& interResult, const bool* wInterType, int& NInter, double min_allowed_dist) const {
    
    using Contact = NeighborSearch::Contact;

    for (ItCCycle itLC = ligand.firstCycle(); itLC != ligand.lastCycle(); ++itLC) {
        Cycle& ligCycle = **itLC;
        if (!ligCycle.isAromatic())
            continue;

        Atom& ligCtr = ligCycle.getCenter();
        ligCycle.calcVector();

        // KD-tree query around ligand ring center
        std::array<double,3> q{{ligCtr.fixpos.x, ligCtr.fixpos.y, ligCtr.fixpos.z}};
        double searchRadius = std::max(1.5 * max_allowed_dist, 10.0);
        std::vector<Contact> hits = neighborSearch.query({q}, searchRadius);
        // Canonical order: receptor point order, not KD-tree traversal order
        if (canonicalOrder) {
            std::sort(hits.begin(), hits.end(), [](const Contact& a, const Contact& b) {
                return a.protein_idx < b.protein_idx;
            });
        }

        // We collect unique protein rings
        std::vector<Cycle*> protCycles; 

        // We examine every hits
        for (const Contact& h : hits) {

            Atom& prot = *proteinAtoms[h.protein_idx];
            double dist = std::sqrt(h.distance_squared);

            // Not the same molecule
            if (&prot.getParent() == &ligand)
                continue;

            // PI-cation check: to refactor into its own function
            if (wInterType[InterType::PICATION] && prot.props.isCation() && dist <= params.Dist_PiCation && dist >= min_allowed_dist) {
                double ang = ligCtr.fixpos.calcAngle(ligCycle.getNormVector(), prot.fixpos);

                if (normalAngleWithin(ang, params.Angl_PiCation, params.AngT_PiCation, true))
                    addInteraction(interResult, prot, ligCtr, dist, NInter, &ang, InterType::PICATION);
            }

            // Aromatic center vector protCycles (DuAr)
            if (prot.getName() == "DuAr" && dist >= min_allowed_dist && dist <= 10.0) {
                if (Cycle* c = prot.getParent().getCycleFromCenter(&prot))
                    protCycles.push_back(c);
            }
        }

        // Filter to unique protein cycles, in cycle load order (not address order)
        std::sort(protCycles.begin(), protCycles.end(), [&](Cycle* a, Cycle* b) {
            return cycleRank(complex, a) < cycleRank(complex, b);
        });
        protCycles.erase(std::unique(protCycles.begin(), protCycles.end()), protCycles.end());

        // Check for interactions with ligand/protein ring pair
        for (Cycle* cp : protCycles) {
            
            Cycle& cycleP = *cp;
            double centerDist = cycleP.getFixpos().calcDist(ligCycle.getFixpos());
            if(centerDist > max_allowed_dist)
                continue;

            // Face-face / Edge-face
            cycleP.calcVector();

            bool face = false; 
            int edge = 0;
            bool abort = false;

            double faceAngle = -10000.0;
            double edgeAngle = -10000.0;

            for (size_t i = 0; i < ligCycle.getNumAtom() && !abort; ++i) {
                
                Atom& aL = *ligCycle.getAtom(i);
                if (!aL.isCarbon())
                    continue;
                
                const Coords& nL = ligCycle.getNormVector(i);

                for (size_t j = 0; j < cycleP.getNumAtom(); ++j) {
                    
                    Atom& aP = *cycleP.getAtom(j);
                    if (!aP.isCarbon()) 
                        continue;

                    double d = aL.calcFixpos(aP);
                    
                    if (d > params.Dist_Arom * 3) { 
                        abort = true; 
                        break; 
                    }

                    const Coords& nP = cycleP.getNormVector(j);
                    // Unit normals: clamp the rounding of (anti)parallel ones,
                    // acos would return NaN and the pair would be ignored
                    const double cosine = (aL.fixpos.x - nL.x) * (aP.fixpos.x - nP.x) +
                                          (aL.fixpos.y - nL.y) * (aP.fixpos.y - nP.y) +
                                          (aL.fixpos.z - nL.z) * (aP.fixpos.z - nP.z);
                    double ang = acos(std::clamp(cosine, -1.0, 1.0));

                    if (d < params.Dist_Arom && d > params.dist_Arom) {
                        // face-face
                        if ((ang > params.Angl_AromFF - params.AngT_AromFF &&
                             ang < params.Angl_AromFF + params.AngT_AromFF) ||
                            (ang > M_PI + params.Angl_AromFF - params.AngT_AromFF &&
                             ang < M_PI + params.Angl_AromFF + params.AngT_AromFF) ||
                            (ang > params.Angl_AromFF - params.AngT_AromFF - M_PI &&
                             ang < params.Angl_AromFF + params.AngT_AromFF - M_PI))
                        {
                            face = true;
                            faceAngle = ang;
                        }
                            

                        // edge-face
                        if ((ang > params.Angl_AromEF - params.AngT_AromEF &&
                             ang < params.Angl_AromEF + params.AngT_AromEF) ||
                            (ang > M_PI + params.Angl_AromEF - params.AngT_AromEF &&
                             ang < M_PI + params.Angl_AromEF + params.AngT_AromEF) ||
                            (ang > params.Angl_AromEF - params.AngT_AromEF - M_PI &&
                             ang < params.Angl_AromEF + params.AngT_AromEF - M_PI))
                        {
                            ++edge;
                            edgeAngle = ang;
                        }
                            
                    }
                }
            }

            if (face && wInterType[InterType::ARFACEFACE])
                addInteraction(interResult, cycleP.getCenter(), ligCycle.getCenter(), centerDist, NInter, &faceAngle, InterType::ARFACEFACE);
            else if (edge > 5 && wInterType[InterType::AREDGEFACE])
                addInteraction(interResult, cycleP.getCenter(), ligCycle.getCenter(), centerDist, NInter, &edgeAngle, InterType::AREDGEFACE);
        }
    }
}

void Interactions::processHydrophobicInteraction(Atom& atomL, Atom& atomP, double dist, bool oldh, InterResults& interResult, std::map<Residu*, ICMole::resbest>& hydlist, const NeighborSearch& neighborSearch, const std::vector<Atom*>& proteinAtoms) const {
    
    if (!wInterType[InterType::HYDROPHOBIC])
        return;
    if (!atomL.props.isHydrophobic() || !atomP.props.isHydrophobic())
        return;
    if (atomL.props.isAromatic() && atomP.props.isAromatic())
        return;
    if (dist < params.dist_Hyd || dist > params.Dist_Hyd)
        return;

    
    if (!oldh) {
        std::array<double,3> q {{ atomP.fixpos.x, atomP.fixpos.y, atomP.fixpos.z }};
        std::vector<std::array<double,3>> query {q};

        const double density_radius = 4.5;
        auto neighbours = neighborSearch.query(query, density_radius);

        int nbatm = 0, nbhyd = 0;
        for (const auto& hit : neighbours) {
            Atom* nb = proteinAtoms[hit.protein_idx];
            if (nb->isHydrogen())
                continue;

            ++nbatm;
            if (nb->props.isHydrophobic()) 
                ++nbhyd;
        }

        if (nbatm == 0 || (100.0 * nbhyd / nbatm) <= 50.0)
            return;
    }

    Residu* res = atomP.getResidu();
    auto it = hydlist.find(res);

    if (it == hydlist.end()) {
        ICMole::resbest r;
        r.atmP = &atomP;
        r.atmL = &atomL;
        r.dist = dist;
        r.id   = 0;
        hydlist.emplace(res, r);
    }

    else if (dist < it->second.dist) {
        it->second.atmP = &atomP;
        it->second.atmL = &atomL;
        it->second.dist = dist;
    }
}


namespace {

// Group rings into fused systems: rings sharing a bond (two atoms) belong to
// the same system, transitively. Returns one system id per ring.
std::vector<size_t> fusedSystems(const std::vector<Cycle*>& rings)
{
    std::vector<size_t> parent(rings.size());
    std::iota(parent.begin(), parent.end(), 0);
    auto find = [&](size_t i) {
        while (parent[i] != i) i = parent[i] = parent[parent[i]];
        return i;
    };

    for (size_t i = 0; i < rings.size(); ++i)
        for (size_t j = i + 1; j < rings.size(); ++j)
        {
            size_t shared = 0;
            for (ItCAtom itA = rings[i]->first(); itA != rings[i]->end(); ++itA)
                if (rings[j]->hasAtom(**itA)) ++shared;
            if (shared >= 2) parent[find(i)] = find(j);
        }

    std::vector<size_t> system(rings.size());
    for (size_t i = 0; i < rings.size(); ++i) system[i] = find(i);
    return system;
}

// Least-squares plane through the atoms: centroid, and unit normal taken as the
// eigenvector of the smallest eigenvalue of the coordinate covariance matrix
// (cyclic Jacobi on the symmetric 3x3 matrix).
void fitPlane(const AtomList& atoms, Coords& centroid, Coords& normal)
{
    double cx = 0, cy = 0, cz = 0;
    for (const Atom* a : atoms) { cx += a->fixpos.x; cy += a->fixpos.y; cz += a->fixpos.z; }
    const double n = static_cast<double>(atoms.size());
    cx /= n; cy /= n; cz /= n;
    centroid.setCoords(cx, cy, cz);

    double m[3][3] = {{0,0,0},{0,0,0},{0,0,0}};
    for (const Atom* a : atoms)
    {
        const double d[3] = {a->fixpos.x - cx, a->fixpos.y - cy, a->fixpos.z - cz};
        for (int r = 0; r < 3; ++r)
            for (int c = 0; c < 3; ++c) m[r][c] += d[r] * d[c];
    }

    double v[3][3] = {{1,0,0},{0,1,0},{0,0,1}};
    for (int sweep = 0; sweep < 50; ++sweep)
    {
        if (m[0][1]*m[0][1] + m[0][2]*m[0][2] + m[1][2]*m[1][2] < 1e-24) break;
        for (int p = 0; p < 2; ++p)
            for (int q = p + 1; q < 3; ++q)
            {
                if (std::fabs(m[p][q]) < 1e-30) continue;
                const double theta = (m[q][q] - m[p][p]) / (2.0 * m[p][q]);
                const double t = (theta >= 0 ? 1.0 : -1.0) / (std::fabs(theta) + std::sqrt(theta*theta + 1.0));
                const double c = 1.0 / std::sqrt(t*t + 1.0), s = t * c;
                for (int k = 0; k < 3; ++k)
                {
                    const double mkp = m[k][p], mkq = m[k][q];
                    m[k][p] = c*mkp - s*mkq; m[k][q] = s*mkp + c*mkq;
                }
                for (int k = 0; k < 3; ++k)
                {
                    const double mpk = m[p][k], mqk = m[q][k];
                    m[p][k] = c*mpk - s*mqk; m[q][k] = s*mpk + c*mqk;
                }
                for (int k = 0; k < 3; ++k)
                {
                    const double vkp = v[k][p], vkq = v[k][q];
                    v[k][p] = c*vkp - s*vkq; v[k][q] = s*vkp + c*vkq;
                }
            }
    }

    int low = 0;
    for (int k = 1; k < 3; ++k) if (m[k][k] < m[low][low]) low = k;
    normal.setCoords(v[0][low], v[1][low], v[2][low]);
}

} // namespace


bool InteractionSettings::parseOption(const std::string& name, const std::string& value)
{
    if (name == "-mergeStack") {
        stackMerge = Interactions::parseStackMerge(value);
        return true;
    }

    // Distances in Angstrom; angles given in degrees, stored in radian
    static const std::map<std::string, double InteractionParameters::*> numeric = {
        {"-D_Hb",  &InteractionParameters::Dist_H},      {"-d_Hb",  &InteractionParameters::dist_H},
        {"-D_Hyd", &InteractionParameters::Dist_Hyd},    {"-d_Hyd", &InteractionParameters::dist_Hyd},
        {"-D_Io",  &InteractionParameters::Dist_Ionic},  {"-d_Io",  &InteractionParameters::dist_Ionic},
        {"-D_Me",  &InteractionParameters::Dist_Metal},  {"-d_Me",  &InteractionParameters::dist_Metal},
        {"-D_Ar",  &InteractionParameters::Dist_Arom},   {"-d_Ar",  &InteractionParameters::dist_Arom},
        {"-D_Pic", &InteractionParameters::Dist_PiCation}, {"-d_Pic", &InteractionParameters::dist_PiCation},
        {"-D_WHb", &InteractionParameters::Dist_WHBond}, {"-d_WHb", &InteractionParameters::dist_WHBond},
        {"-a_H",    &InteractionParameters::Angl_H},       {"-at_H",    &InteractionParameters::AngT_H},
        {"-a_ArFF", &InteractionParameters::Angl_AromFF},  {"-at_ArFF", &InteractionParameters::AngT_AromFF},
        {"-a_ArEF", &InteractionParameters::Angl_AromEF},  {"-at_ArEF", &InteractionParameters::AngT_AromEF},
        {"-a_Pic",  &InteractionParameters::Angl_PiCation},{"-at_Pic",  &InteractionParameters::AngT_PiCation}};

    const auto it = numeric.find(name);
    if (it == numeric.end()) return false;

    char* end = nullptr;
    const double number = std::strtod(value.c_str(), &end);
    if (value.empty() || *end != '\0' || !std::isfinite(number))
        throw MoleExcept(3020103, "InteractionSettings::parseOption",
                         "Invalid numeric value for " + name + ": '" + value + "'");
    const bool isAngle = name.compare(0, 3, "-a_") == 0 || name.compare(0, 4, "-at_") == 0;
    params.*(it->second) = isAngle ? number * M_PI / 180.0 : number;
    return true;
}


StackMerge Interactions::parseStackMerge(const std::string& value)
{
    if (value == "center")  return StackMerge::CENTER;
    if (value == "closest") return StackMerge::CLOSEST;
    if (value == "noMerge") return StackMerge::NONE;
    throw MoleExcept(3020102, "Interactions::parseStackMerge",
                     "-mergeStack value must be 'closest' or 'noMerge' (default: center), got '" + value + "'");
}


/*
    Merge the aromatic stackings formed between the same two fused ring systems.
    A fused ligand ring system (e.g. a naphthalene) facing a fused receptor ring
    system (e.g. TRP, guanine) gives one stacking per ring pair; they are grouped
    per (ligand ring system, receptor residue ring system, interaction type):
    - CLOSEST, and Edge/Face in any mode: keep the shortest centre-centre stacking.
    - CENTER (Face/Face): replace the group by one stacking between the planes
      fitted on all the rings of the group on each side (rings that individually
      passed the stacking distance/angle criteria only).
*/
void Interactions::mergeStackings(Molecule& ligand, InterResults& interResult) const
{
    std::vector<InterPoint>& inters = interResult.listInters;

    // Ligand fused aromatic ring systems, over all ligand aromatic rings so that
    // two stacking rings fused through a third one still share a system.
    std::vector<Cycle*> ligRings;
    for (ItCCycle itC = ligand.firstCycle(); itC != ligand.lastCycle(); ++itC)
        if ((*itC)->isAromatic()) ligRings.push_back(*itC);
    const std::vector<size_t> ligSysIds = fusedSystems(ligRings);
    std::map<const Cycle*, size_t> ligSystem;
    for (size_t i = 0; i < ligRings.size(); ++i) ligSystem[ligRings[i]] = ligSysIds[i];

    // Group stackings per (ligand system, receptor residue, type), groups kept in
    // detection order (not residue address order) for a reproducible output
    std::map<std::tuple<size_t, const Residu*, unsigned int>, size_t> groupIndex;
    std::vector<std::vector<size_t>> groups;
    for (size_t i = 0; i < inters.size(); ++i)
    {
        const InterPoint& ip = inters[i];
        if (ip.merged_to != -1) continue;
        if (ip.interaction != InterType::ARFACEFACE && ip.interaction != InterType::AREDGEFACE) continue;

        const Cycle* cycL = ligand.getCycleFromCenter(ip.Lig_Ref);
        const Cycle* cycP = ip.Prot_Ref->getParent().getCycleFromCenter(ip.Prot_Ref);
        if (cycL == nullptr || cycP == nullptr || ligSystem.count(cycL) == 0) continue;

        const auto key = std::make_tuple(ligSystem[cycL], static_cast<const Residu*>(cycP->getAtom(0)->getResidu()), ip.interaction);
        const auto found = groupIndex.emplace(key, groups.size());
        if (found.second) groups.emplace_back();
        groups[found.first->second].push_back(i);
    }

    for (const std::vector<size_t>& members : groups)
    {
        if (members.size() < 2) continue;

        // Split the residue side into fused ring systems (standard residues have one)
        std::vector<Cycle*> protRings;
        for (size_t idx : members)
        {
            Cycle* cycP = inters[idx].Prot_Ref->getParent().getCycleFromCenter(inters[idx].Prot_Ref);
            if (std::find(protRings.begin(), protRings.end(), cycP) == protRings.end()) protRings.push_back(cycP);
        }
        const std::vector<size_t> protSysIds = fusedSystems(protRings);
        std::map<size_t, std::vector<size_t>> subGroups;
        for (size_t idx : members)
        {
            Cycle* cycP = inters[idx].Prot_Ref->getParent().getCycleFromCenter(inters[idx].Prot_Ref);
            const size_t pos = std::find(protRings.begin(), protRings.end(), cycP) - protRings.begin();
            subGroups[protSysIds[pos]].push_back(idx);
        }

        for (const auto& sub : subGroups)
        {
            const std::vector<size_t>& stack = sub.second;
            if (stack.size() < 2) continue;

            // Closest ring pair (first one on ties, i.e. detection order)
            size_t best = stack.front();
            for (size_t idx : stack)
                if (inters[idx].dist < inters[best].dist) best = idx;

            if (stackMerge == StackMerge::CLOSEST || inters[best].interaction == InterType::AREDGEFACE)
            {
                for (size_t idx : stack)
                    if (idx != best) inters[idx].merged_to = inters[best].point;
                continue;
            }

            // CENTER, Face/Face: planes fitted on all the stacking rings of each side
            std::vector<Cycle*> ringsL, ringsP;
            for (size_t idx : stack)
            {
                Cycle* cycL = ligand.getCycleFromCenter(inters[idx].Lig_Ref);
                Cycle* cycP = inters[idx].Prot_Ref->getParent().getCycleFromCenter(inters[idx].Prot_Ref);
                if (std::find(ringsL.begin(), ringsL.end(), cycL) == ringsL.end()) ringsL.push_back(cycL);
                if (std::find(ringsP.begin(), ringsP.end(), cycP) == ringsP.end()) ringsP.push_back(cycP);
            }
            AtomList atomsL, atomsP;
            for (Cycle* cyc : ringsL)
                for (ItCAtom itA = cyc->first(); itA != cyc->end(); ++itA)
                    if (std::find(atomsL.begin(), atomsL.end(), *itA) == atomsL.end()) atomsL.push_back(*itA);
            for (Cycle* cyc : ringsP)
                for (ItCAtom itA = cyc->first(); itA != cyc->end(); ++itA)
                    if (std::find(atomsP.begin(), atomsP.end(), *itA) == atomsP.end()) atomsP.push_back(*itA);

            Coords centroidL, centroidP, normalL, normalP;
            fitPlane(atomsL, centroidL, normalL);
            fitPlane(atomsP, centroidP, normalP);

            // Angle between the fitted planes. Normal signs are arbitrary (as for
            // the per-ring angle, where parallel reads ~0 or ~180 degrees), so
            // report it on the same side of 90 degrees as the closest pair's angle
            const double cosAng = std::fabs(normalL.x*normalP.x + normalL.y*normalP.y + normalL.z*normalP.z);
            double angle = std::acos(std::min(1.0, cosAng));
            if (inters[best].angle > M_PI / 2) angle = M_PI - angle;
            const double dist = centroidL.calcDist(centroidP);

            InterPoint merged(static_cast<int>(inters.size()),
                              inters[best].Prot_Ref, inters[best].Lig_Ref,
                              (centroidL + centroidP) / 2, InterType::ARFACEFACE, dist, angle);
            merged.stackMerged    = true;
            merged.protCentroid   = centroidP;
            merged.ligCentroid    = centroidL;
            merged.mergedLigAtoms = atomsL;
            merged.mergedProtAtoms = atomsP;

            for (size_t idx : stack) inters[idx].merged_to = merged.point;
            inters.push_back(merged);
        }
    }
}


/*
    Merge close proximity interactions within a molecule for optimization purposes.
    It looks for hydrophobic interactions between atoms in the molecule and combine them if they are close
*/
void Interactions::mergeInteractions(InterResults& interResult) const
{
    int NInter;
    Coords new_center;
    Atom *new_atmP = nullptr, *new_atmL = nullptr;
    bool modif = true ; double dist;
    
    while (modif)
    {
        modif = false;
        // tmp vector for new interpoints
        std::vector<InterPoint> new_interpoints;
        const size_t orig_size = interResult.listInters.size();
        for (size_t inter_i=0; inter_i < interResult.listInters.size();++inter_i)
        {
            InterPoint &intPi = interResult.listInters.at(inter_i);

            if (intPi.interaction != InterType::HYDROPHOBIC
                    ||  intPi.merged_to != -1) continue;

            const size_t sizeList=interResult.listInters.size();

            for (size_t inter_j=inter_i+1; inter_j < sizeList;++inter_j)
            {
                InterPoint &intPj = interResult.listInters.at(inter_j);

                if (intPj.interaction != InterType::HYDROPHOBIC
                        ||  intPj.merged_to != -1 || intPi.point==intPj.point) continue;
                dist = intPi.center.calcDist(intPj.center,1.1);
                if ( dist > 1 ) continue;
                
                modif=true;
                NInter = static_cast<int>(orig_size + new_interpoints.size());
                new_center=(intPj.center+intPi.center)/2;

                if (new_center.calcDist(intPi.Prot_Ref->fixpos) <
                        new_center.calcDist(intPj.Prot_Ref->fixpos) )
                {
                    new_atmP=intPi.Prot_Ref;
                }else new_atmP=intPj.Prot_Ref;

                if (new_center.calcDist(intPi.Lig_Ref->fixpos) < new_center.calcDist(intPj.Lig_Ref->fixpos ))
                {
                    new_atmL=intPi.Lig_Ref;
                }else new_atmL=intPj.Lig_Ref;
                InterPoint IntP(NInter,
                                new_atmP,
                                new_atmL,
                                new_center,
                                InterType::HYDROPHOBIC,(intPi.dist<intPj.dist)? intPi.dist:intPj.dist);

                new_interpoints.push_back(IntP);
                if (intPi.merged_to != -1)
                {
                    for (size_t inter_k=0; inter_k < interResult.listInters.size();++inter_k)
                    {
                        InterPoint &intPk = interResult.listInters.at(inter_k);
                        if (intPk.merged_to == intPi.merged_to) intPk.merged_to=NInter;

                    }
                }
                intPi.merged_to=NInter;
                if (intPj.merged_to != -1)
                {
                    for (size_t inter_k=0; inter_k < interResult.listInters.size();++inter_k)
                    {
                        InterPoint &intPk = interResult.listInters.at(inter_k);
                        if (intPk.merged_to == intPj.merged_to) intPk.merged_to=NInter;

                    }
                }
                intPj.merged_to=NInter;
                NInter++;

            } //END inter_j
        } //END inter_i
        interResult.listInters.insert(interResult.listInters.end(), new_interpoints.begin(), new_interpoints.end());
    } //END WHILE
}


std::string Interactions::toString(const InterResults& interResult) const {
    ostringstream oss;

    // Stores ligand cycle atoms per interaction index
    std::map<int, std::vector<std::string>> ligandCycleAtoms; 

    for (std::vector<InterPoint>::const_iterator it = interResult.listInters.begin();
         it != interResult.listInters.end(); it++)
    {
        const InterPoint& interpt = *it;
        if (interpt.merged_to != -1) continue;

        switch (interpt.interaction)
        {
        case InterType::HBOND_LIG:   oss << "HBond_LIG         "; break;
        case InterType::HBOND_PROT:  oss << "HBond_PROT        "; break;
        case InterType::IONIC_LIG:   oss << "Ionic_LIG         "; break;
        case InterType::IONIC_PROT:  oss << "Ionic_PROT        "; break;
        case InterType::METAL:       oss << "Metal_Acceptor    "; break;
        case InterType::HYDROPHOBIC: oss << "Hydrophobic       "; break;
        case InterType::ARFACEFACE:  oss << "Aromatic_Face/Face"; break;
        case InterType::AREDGEFACE:  oss << "Aromatic_Edge/Face"; break;
        case InterType::PICATION:    oss << "Pi/Cation         "; break;
        case InterType::WHBOND_LIG:  oss << "Weak_HBond_LIG    "; break;
        case InterType::WHBOND_PROT: oss << "Weak_HBond_PROT   "; break;
        }

        if (interpt.interaction != InterType::AREDGEFACE
            && interpt.interaction != InterType::ARFACEFACE
            && interpt.interaction != InterType::PICATION)
        {
            oss << "\t"; oss.setf(ios::left);
            oss << "|" << interpt.Prot_Ref->getIdentifier();
            oss << "\t|" << interpt.Lig_Ref->getIdentifier();
            oss << "\t|" << interpt.point;
            oss << "\t|"; oss.width(7); oss.setf(ios::right); oss << interpt.dist;
            oss << "\t|";
            if (interpt.angle != -100000)
                oss << (interpt.angle * 180 / M_PI);
            else
                oss << "/";
        }
        else if (interpt.interaction == InterType::PICATION)
        {
            if (interpt.Prot_Ref->getName() == "DuAr")
            {
                Cycle* cyc = interpt.Prot_Ref->getParent().getCycleFromCenter(interpt.Prot_Ref);
                oss << "\t"; oss.setf(ios::left);
                oss << "|"; oss.width(5); oss.setf(ios::left); oss << cyc->getCenter().getName();
                oss << "|"; oss.width(5); oss.setf(ios::left); oss << "NULL";
                oss << "|"; oss << cyc->getAtom(0)->getResidu()->getIdentifier();
                oss << "\t|" << interpt.Lig_Ref->getIdentifier();
                oss << "\t|" << interpt.point;
                oss << "\t|"; oss.width(7); oss.setf(ios::right); oss << interpt.dist;
                oss << "\t|";
                if (interpt.angle != -100000)
                    oss << (interpt.angle * 180 / M_PI);
                else
                    oss << "/";
            }
            else
            {
                oss << "\t"; oss.setf(ios::left);
                oss << "|" << interpt.Prot_Ref->getIdentifier();
                Cycle* cyc = interpt.Lig_Ref->getParent().getCycleFromCenter(interpt.Lig_Ref);
                oss << "\t";
                oss << "|"; oss.setf(ios::left, ios::adjustfield); oss.width(5); oss << cyc->getCenter().getName();
                oss << "|"; oss.setf(ios::left); oss.width(5); oss << "0";
                oss << "|"; oss << "UNK1001-XX";
                oss << "\t|" << interpt.point;
                oss << "\t|"; oss.width(7); oss.setf(ios::right); oss << interpt.dist;
                oss << "\t|";
                oss << (interpt.angle * 180 / M_PI);
            }
        }
        else // ARFACEFACE - AREDGEFACE
        {
            Cycle* cyc = interpt.Prot_Ref->getParent().getCycleFromCenter(interpt.Prot_Ref);
            oss << "\t";
            oss << "|"; oss.setf(ios::left, ios::adjustfield); oss.width(5); oss << cyc->getCenter().getName();
            oss << "|"; oss.setf(ios::left); oss.width(5); oss << "NULL";
            oss << "|"; oss << cyc->getAtom(0)->getResidu()->getIdentifier();

            cyc = interpt.Lig_Ref->getParent().getCycleFromCenter(interpt.Lig_Ref);
            oss << "\t";
            oss << "|"; oss.setf(ios::left, ios::adjustfield); oss.width(5); oss << cyc->getCenter().getName();
            oss << "|"; oss.setf(ios::left); oss.width(5); oss << "NULL";
            oss << "|"; oss << cyc->getAtom(0)->getResidu()->getIdentifier();

            oss << "\t|" << interpt.point;
            oss << "\t|"; oss.width(7); oss.setf(ios::right); oss << interpt.dist;
            oss << "\t|";
            if (interpt.angle != -100000)
                    oss << (interpt.angle * 180 / M_PI);
                else
                    oss << "/";
        }

        oss << endl;

        // Store ligand cycle atoms for ARFACEFACE and AREDGEFACE interactions mapped by interaction index
        if (interpt.interaction == InterType::ARFACEFACE || interpt.interaction == InterType::AREDGEFACE)
        {
            Cycle* cyc = interpt.Lig_Ref->getParent().getCycleFromCenter(interpt.Lig_Ref);
            if (interpt.stackMerged)
            {
                for (const Atom* atm : interpt.mergedLigAtoms)
                    ligandCycleAtoms[interpt.point].push_back(atm->getName());
            }
            else if (cyc != nullptr)
            {
                for (ItCAtom itA = cyc->first(); itA != cyc->end(); ++itA)
                {
                    ligandCycleAtoms[interpt.point].push_back((*itA)->getName());
                }
            }
        }
    }

    // Ligand cycle atoms printed, grouped by interaction index
    if (!ligandCycleAtoms.empty())
    {
        oss << "\n==== Ligand atoms involved in the aromatic cycle: ====\n";
        for (const auto& entry : ligandCycleAtoms)
        {
            oss << "Interaction " << entry.first << ": ";
            for (const auto& atom : entry.second)
            {
                oss << atom << " ";
            }
            oss << endl;
        }
    }
    return oss.str();
}


void Interactions::interToMOL2(  InterResults& interResult,
                                 const bool&Ligand,
                                 const bool&Protein,
                                 const bool&Center,
                                 const bool&Merge)const
{


    if (interResult.listInters.empty())return;



    bool exists=false;
    Atom *atml;

    const std::string AtmNames[NB_INTTYPE]= {"","N"   ,"O"  ,"NZ" ,"OD1","CA","Zn","CZ","CZ","","", "Zn"};
    const std::string mol2Names[NB_INTTYPE]={"","N.am","O.2","N.4","O.co2"  ,"C.3","Zn","C.ar","C.ar","","","O.co2"};
    const std::string AtomicName[NB_INTTYPE]={"","N"   ,"O"  ,"N" ,"O","C","Zn","C","C","","","O"};
    unsigned int NAtm=1;
    Molecule& mole=interResult.Ints;
    mole.clear();
    if (Merge) mole.setMoleType(MoleType::INT_MERG);
    else if (Ligand && !Protein && !Center) mole.setMoleType(MoleType::INT_LIG);
    else if (!Ligand && Protein && !Center) mole.setMoleType(MoleType::INT_PROT);
    else if (!Ligand && !Protein && Center) mole.setMoleType(MoleType::INT_CENT);
    else mole.setMoleType(MoleType::INT_MERG);


    if (Ligand || Merge)
    {



        Residu *listRes[NB_INTTYPE]={(Residu*)NULL,

                                     &mole.addResidu("Z",1,"SEL"),
                                     &mole.addResidu("Z",2,"ALL"),
                                     &mole.addResidu("Z",3,"LYL"),
                                     &mole.addResidu("Z",4,"ASL"),
                                     &mole.addResidu("Z",5,"GLL"),
                                     &mole.addResidu("Z",7,"ZIL"),
                                     &mole.addResidu("Z",6,"PHL"),
//                                     &mole.addResidu("Z",6,"PHL"),
                                     (Residu*)NULL,(Residu*)NULL,(Residu*)NULL};
        listRes[InterType::AREDGEFACE]=listRes[InterType::ARFACEFACE];

        for (size_t i=0; i< interResult.listInters.size();++i)
        {
            InterPoint &interP=interResult.listInters.at(i);
            if (interP.merged_to != -1)continue;
            exists=false;
            for (ItCAtom itC = mole.firstAtom();itC != mole.lastAtom();itC++)
            {
                Atom &atm = **itC;
                if (atm.fixpos.calcDist(interP.ligPoint()) > 0.005)continue;
                if (atm.getName()== AtmNames[interP.interaction]){ exists=true;break;}
            }
            if (exists)continue;
            if (listRes[interP.interaction] == (Residu*)NULL)continue;
            atml=&mole.addAtom(AtomicName[interP.interaction],
                    interP.ligPoint(),
                    AtmNames[interP.interaction],
                    mol2Names[interP.interaction],
                    listRes[interP.interaction]);
            atml->setFNum(NAtm);++NAtm;
            atml->setTNum(i);
            atml->setPartialCharge(interP.Lig_Ref->getPartialCharge());

        }

    }
    if (Protein || Merge)
    {

        Residu *listRes[NB_INTTYPE]={(Residu*)NULL,

                                     &mole.addResidu("Z",1,"SEP"),
                                     &mole.addResidu("Z",2,"ALP"),
                                     &mole.addResidu("Z",3,"LYP"),
                                     &mole.addResidu("Z",4,"ASP"),
                                     &mole.addResidu("Z",5,"GLP"),
                                     &mole.addResidu("Z",7,"ZIP"),
                                     &mole.addResidu("Z",6,"PHP"),
                                     //                                     &mole.addResidu("Z",6,"PHP"),
                                     (Residu*)NULL,(Residu*)NULL,(Residu*)NULL};
        listRes[InterType::AREDGEFACE]=listRes[InterType::ARFACEFACE];

        for (size_t i=0; i< interResult.listInters.size();++i)
        {
            InterPoint &interP=interResult.listInters.at(i);
            if (interP.merged_to != -1)continue;
            exists=false;
            for (ItCAtom itC = mole.firstAtom();itC != mole.lastAtom();itC++)
            {
                Atom &atm = **itC;
                if (atm.fixpos.calcDist(interP.protPoint()) > 0.005)continue;
                if (atm.getName()== AtmNames[interP.interaction]){ exists=true;break;}
            }
            if (exists)continue;
            if (listRes[interP.interaction] == (Residu*)NULL)continue;
            atml=&mole.addAtom(AtomicName[interP.interaction],
                    interP.protPoint(),
                    AtmNames[interP.interaction],
                    mol2Names[interP.interaction],
                    listRes[interP.interaction]);
            atml->setFNum(NAtm);++NAtm;
            atml->setTNum(i);

        }

    }
    if (Center || Merge)
    {


        Residu *listRes[NB_INTTYPE]={(Residu*)NULL,

                                     &mole.addResidu("Z",1,"SEC"),
                                     &mole.addResidu("Z",2,"ALC"),
                                     &mole.addResidu("Z",3,"LYC"),
                                     &mole.addResidu("Z",4,"ASC"),
                                     &mole.addResidu("Z",5,"GLC"),
                                     &mole.addResidu("Z",7,"ZIC"),
                                     &mole.addResidu("Z",6,"PHC"),
                                     //                                     &mole.addResidu("Z",6,"PHC"),
                                     (Residu*)NULL,(Residu*)NULL,(Residu*)NULL};
        listRes[InterType::AREDGEFACE]=listRes[InterType::ARFACEFACE];

        for (size_t i=0; i< interResult.listInters.size();++i)
        {
            exists = false;
            InterPoint &interP=interResult.listInters.at(i);
            if (interP.merged_to != -1)continue;
            if (listRes[interP.interaction] == (Residu*)NULL)continue;
            for (ItCAtom itC = mole.firstAtom();itC != mole.lastAtom();itC++)
            {
                Atom &atm = **itC;
                if (atm.fixpos.calcDist(interP.center) > 0.005)continue;
                if (atm.getName()== AtmNames[interP.interaction]){
                    exists=true;
//                    cout << "superposé Center ";
                    atm.setTNum(interP.point);
//                    for (int flo:atm.getTNum())
//                        cout << flo << " ";
//                    cout << endl;
                    break;

                }
            }
            if (exists)continue;
            atml=&mole.addAtom(AtomicName[interP.interaction],
                    interP.center,
                    AtmNames[interP.interaction],
                    mol2Names[interP.interaction],
                    listRes[interP.interaction]);
            atml->setFNum(NAtm);++NAtm;
//            atml->setTNum(i);
            atml->setTNum(interP.point);
        }
    }




}

void Interactions::calcenfouiss(string mol_name) // calcul l'enfouissement des interfaces
{

    cout << "calcul enfouiss"<< endl;
    VolSite volsite(complex);
    volsite.proj(55-20,false);
    MoleReader mread2;

    string PDB_name =     complex.getMole(0)->getName();
    string enffile = "../../ints.enfs"; //*$

    ofstream offenf;
    if (fopen(enffile.c_str(),"r")==NULL)
    {
        offenf.open(enffile.c_str(),ios::out|ios::app);
    }
    else
    {
        offenf.open(enffile.c_str(),ios::out|ios::app);
    }

    //        cout << A << "-" <<  B << " avec "  << intersize[i]->size << endl;
    //        cout << PDB_name+"_ints_"+A+"_"+B+".mol2" << endl;
    Molecule test;
    mread2.loadNewFile(mol_name+".mol2");
    mread2.loadNextMolecule(test,MoleType::LIGAND);


    //        cout << "ma proteine " << test.toString() << endl;
    //        return;

    vector<double> FGPCount;
    vector<vector<double> > FGPBuried;
    for (size_t j=0;j<8;++j)
    {
        FGPCount.push_back(0);
        if (j==0)continue;
        vector<double> tmp;
        for (size_t j=0;j<10;++j)tmp.push_back(0); FGPBuried.push_back(tmp);
    }
    for (size_t iAtm=0; iAtm < test.numAtom();++iAtm)
    {
        const Atom& atm= test.getAtom(iAtm);
        Box* box = volsite.getGrid().getBox(atm.fixpos);
        //cout << atm.getName()<<"\t"<<box->getId()<< " " << atm.fixpos.calcDist(box->fixpos)<< " " << volsite.getProjValue(*box)<<endl;
        double pos= floor((volsite.getProjValue(*box)-30)/10);
        if (offenf.is_open())
        {
            offenf  << atm.getName()<< " " << volsite.getProjValue(*box)  << endl;
        }

        //            cout << volsite.getProjValue(*box) << "\t col : " << pos+1 << endl;
        //pas de distinction protein-lignadd
        //passer tous les <5 a <7
        if (atm.getName()=="CA")      {FGPBuried[0][pos]+=1;FGPCount[1]++;FGPCount[0]++;}
        else if (atm.getName()=="O")  {FGPBuried[1][pos]+=1;FGPCount[2]++;FGPCount[0]++;}
        else if (atm.getName()=="OD1"){FGPBuried[2][pos]+=1;FGPCount[3]++;FGPCount[0]++;}
        else if (atm.getName()=="N")  {FGPBuried[1][pos]+=1;FGPCount[2]++;FGPCount[0]++;}
        else if (atm.getName()=="NZ") {FGPBuried[2][pos]+=1;FGPCount[3]++;FGPCount[0]++;}
        else if (atm.getName()=="CZ") {FGPBuried[3][pos]+=1;FGPCount[4]++;FGPCount[0]++;}
        else if (atm.getName()=="Zn") {FGPBuried[4][pos]+=1;FGPCount[5]++;FGPCount[0]++;}
    }
    for (size_t i=0; i<4;++i)
    {

        for (size_t j=0;j<10;++j)
        {
            if (FGPBuried[i][j]==0)continue;
            //                    cout << i << ":" << j << "valeur " << FGPBuried[i][j]<< endl;
            FGPBuried[i][j]=FGPBuried[i][j];

        }
        FGPCount[i+1]=FGPCount[i+1]/FGPCount[0]*100.0;

    }

    //    cout <<complex.ge<<"\t";
    ofstream ofscore;
    ofscore.open("../../descriptor.sre", ios::out|ios::app);
    for (size_t i=0;i<=4;++i) {
        cout << FGPCount[i]<< " ";
        ofscore << FGPCount[i]<< " ";
    }
    for (size_t i=0; i<4;++i) // 4 sans metal 5 avec metal
    {

        for (size_t j=0;j<10;++j)
        {

            cout << FGPBuried[i][j]<< " ";
            ofscore <<FGPBuried[i][j]<< " ";
        }

    }


    cout <<"#"<< PDB_name << endl;

    ofscore <<"#"<< PDB_name<< endl;
    ofscore.close();
    offenf.close();

    return;
}


void Interactions::loadTripletsComb(const bool full)
{
    ostringstream oss;
    ifstream Finput;
    oss << ICMole::get_IChem_LIB_Path()<<"/datas/PH4_list_6_7"<< ((full)? "F":"M")<<".csv";
    Finput.open(oss.str().c_str(),ios::in);
    if (!Finput.is_open()) {cerr << "ERROR WHILE OPENING " << oss.str()<<endl;return;}


    const unsigned int _pos=7;
    const unsigned int dist_size=6;
    map<char,int> Prop_To_Int;
    string ligne;
    Prop_To_Int.insert(pair<char,int>('A',InterType::HBOND_PROT));
    Prop_To_Int.insert(pair<char,int>('B',InterType::HBOND_LIG));
    Prop_To_Int.insert(pair<char,int>('C',InterType::IONIC_PROT));
    Prop_To_Int.insert(pair<char,int>('D',InterType::IONIC_LIG));
    Prop_To_Int.insert(pair<char,int>('E',InterType::AREDGEFACE));
    Prop_To_Int.insert(pair<char,int>('F',InterType::HYDROPHOBIC));
    Prop_To_Int.insert(pair<char,int>('G',InterType::METAL));

//    HBOND_PROT=1,  /*!< HBond Protein donor        */
//    HBOND_LIG=2,  /*!< HBond Ligand donor         */
//    IONIC_PROT=3,  /*!< Ionic Protein cation       */
//    IONIC_LIG=4,  /*!< Ionic Ligand cation        */
//    HYDROPHOBIC=5,  /*!< Hydrophobic                */
//    METAL=6,  /*!< Metal acceptor interaction */
//    ARFACEFACE=7,  /*!< Aromatic face to face      */
//    AREDGEFACE=8,  /*!< Aromatic edge to face      */
//    PICATION=9,  /*!< PI cation                  */
//    WHBOND_LIG=10,
//    WHBOND_PROT=11,

    path_dist = new double[7];
    path_dist[0]=0;
    path_dist[1]=4;
    path_dist[2]=6;
    path_dist[3]=9;
    path_dist[4]=13;
    path_dist[5]=17;
    path_dist[6]=32;

    path_dist_size=6;




    //  if (debug){
    //      cout << "DEBUG ******************************************************"<<endl
    //           << "DEBUG ********** LOADING TRIPLETS COMBINAISONS *************"<<endl
    //           << "DEBUG ******************************************************"<<endl;
    //      cout << oss.str() <<endl;
    //      cout << "DEBUG Number of dist_size : " << dist_size <<endl
    //           << "DEBUG Number of interaction groups : " << _pos <<endl;
    //    }

    for (unsigned int i=0; i<1000; i++)
        for (unsigned int j=0; j<1000; j++) vect_list[i][j]=-1;


    std::getline( Finput, ligne ); size_triplets=atoi(ligne.c_str());

    //  if (debug)    cout << "Number of possible triplets : "<< (size_triplets+1) <<endl;
    int ni=0,ni2=0,pos=0;

    while (!Finput.eof())
    {
        std::getline( Finput, ligne );
        if (ligne.length() < 8) continue; // Idk why this line is here. But without it, "core dumped" issues occurred
        ni = atoi(ligne.substr(0,3).c_str());
        oss.str("");
        oss << Prop_To_Int[ligne[4]]<<Prop_To_Int[ligne[5]]<<Prop_To_Int[ligne[6]];
        ni2 = atoi(oss.str().c_str());
        pos = atoi(ligne.substr(8).c_str());
        vect_list[ni][ni2]=pos;
        //      if (debug)cout << ni << " " << ni2 << " " << pos <<endl;
        if (ligne[4] == 'E')
        {
            oss.str("");
            oss << InterType::ARFACEFACE<<Prop_To_Int[ligne[5]]<<Prop_To_Int[ligne[6]];
            ni2 = atoi(oss.str().c_str());
            vect_list[ni][ni2]=pos;
            //          if (debug)cout << ni << " " << ni2 << " " << pos <<endl;
        }
        if (ligne[5] == 'E')
        {
            oss.str("");
            oss << Prop_To_Int[ligne[4]]<<InterType::ARFACEFACE<<Prop_To_Int[ligne[6]];
            ni2 = atoi(oss.str().c_str());
            vect_list[ni][ni2]=pos;
            //          if (debug)       cout << ni << " " << ni2 << " " << pos <<endl;
        }
        if (ligne[6] == 'E')
        {
            oss.str("");
            oss << Prop_To_Int[ligne[4]]<<Prop_To_Int[ligne[5]]<<InterType::ARFACEFACE;
            ni2 = atoi(oss.str().c_str());
            vect_list[ni][ni2]=pos;
            //          if (debug)     cout << ni << " " << ni2 << " " << pos <<endl;
        }
    }
    Finput.close();
    Interactions::Load_triplet=true;


}

Fingerprint& Interactions::generateTriplets(InterResults& interResult,const bool full)
{




    if (!Load_triplet) loadTripletsComb(full);

    Fingerprint *fgp = new Fingerprint(size_triplets+1,true);
    double dist1, dist2, dist3;
    double dist11, dist12, dist13;
    const unsigned int size = interResult.listInters.size();
    if (size < 3) { return *fgp;}
    double TableDist[size][size];
    unsigned int IV1=0, IV2=0,IV3=0;

    // Compute the pairwise IPA distances
    for (std::vector<InterPoint>::const_iterator pt1=interResult.listInters.begin();pt1 != interResult.listInters.end();pt1++){
        //  for (ItPInter pt1 = interResult.listInters.begin(); pt1 != interResult.listInters.end(); pt1++){
        IV2=IV1;
        for (std::vector<InterPoint>::const_iterator pt2=pt1 ; pt2 != interResult.listInters.end(); pt2++)	{

            dist1 = getCenter(interResult,pt1->point).calcDist(getCenter(interResult,pt2->point));
            TableDist[IV1][IV2]=dist1;
            TableDist[IV2][IV1]=dist1;
            IV2++;

        }
        IV1++;
    }

    //cout << "#############  BEGIN "<<endl;
    int num=0,num1=0;
    IV1=0; IV2=0;IV3=0;
    int intdist1,intdist2,intdist3;
    unsigned int intP1, intP2,intP3;
    unsigned int intP11, intP12,intP13;
    int nd=0, np=0;
    for (std::vector<InterPoint>::const_iterator pt1=interResult.listInters.begin();pt1 != interResult.listInters.end();pt1++){
        IV2=IV1+1;intP1 = pt1->interaction;
        // TODO: Correct the bug with pt2 = pt1 + 1
        for (std::vector<InterPoint>::const_iterator pt2=pt1 ; pt2 != interResult.listInters.end(); pt2++)	{
            IV3=IV2+1;intP2 = pt2->interaction;
            for (std::vector<InterPoint>::const_iterator pt3 = pt2+1; pt3 != interResult.listInters.end(); pt3++) {
                //  if (!(pt1->interaction == InterType::HYDROPHOBIC|| pt2->interaction == InterType::HYDROPHOBIC || pt3->interaction == InterType::HYDROPHOBIC))continue;
                //  if (pt1->interaction != InterType::HYDROPHOBIC && pt2->interaction != InterType::HYDROPHOBIC && pt3->interaction != InterType::HYDROPHOBIC)continue;
                // cout << "ST"<<endl;
                num1++;
                intP3 = pt3->interaction;
                dist1 = TableDist[IV1][IV2];
                dist2 = TableDist[IV2][IV3];
                dist3 = TableDist[IV3][IV1];


                //                cout << dist1<< " " << dist2 << " " << dist3 << " " << pt1->interaction << " " << pt2->interaction << " " <<pt3->interaction<<endl;
                if (dist1 > dist2+dist3){cerr << "TRIANGULAR INEGALITY NOT VERIFIED !! " <<endl;continue;}
                if (dist2 > dist1+dist3){cerr << "TRIANGULAR INEGALITY NOT VERIFIED !! " <<endl;continue;}
                if (dist3 > dist1+dist2){cerr << "TRIANGULAR INEGALITY NOT VERIFIED !! " <<endl;continue;}


                dist11=dist1;
                intP11=intP1;

                if (dist2 > dist1) {
                    dist11 = dist2;
                    intP11=intP2;
                    dist12=dist1;
                    intP12=intP1;
                } else {
                    dist12=dist2;
                    intP12=intP2;
                }

                if (dist3 > dist11){
                    dist13=dist12;
                    intP13=intP12;
                    dist12=dist11;
                    intP12=intP11;
                    dist11=dist3;
                    intP11=intP3;
                } else if (dist3 > dist12) {
                    dist13=dist12;
                    intP13=intP12;
                    dist12=dist3;
                    intP12=intP3;
                } else {
                    dist13=dist3;
                    intP13=intP3;
                }

                if (dist13 == 0) dist13 = 0.001;
                intdist1 = -1; intdist2=-1;intdist3=-1;
                for (unsigned int pos = 0 ; pos < path_dist_size; pos++) if (dist11 >= path_dist[pos] && dist11 < path_dist[pos+1])   intdist1=(pos+1);
                for (unsigned int pos = 0 ; pos < path_dist_size; pos++) if (dist12 >= path_dist[pos] && dist12 < path_dist[pos+1])   intdist2=(pos+1);
                for (unsigned int pos = 0 ; pos < path_dist_size; pos++) if (dist13 >= path_dist[pos] && dist13 < path_dist[pos+1])   intdist3=(pos+1);

                if (intdist1 == -1 || intdist2 == -1 || intdist3 == -1) continue;
                nd = intdist1*100+intdist2*10+intdist3;
                np = intP11*100+intP12*10+intP13;
                //                if (debug)   cout << nd << " " << np << " " << vect_list[nd][np]<<endl;

               if (vect_list[nd][np] != -1) {
                    fgp->pushOne(vect_list[nd][np]);
                }


                num++;
                IV3++;
            }
            IV2++;
        }
        IV1++;
    }

    //    if (debug) cout << num << " " << num1<<endl;// <<" " << fgp->__ToString()<<endl;

    return *fgp;
}


// ╔══════════════════════════════════════════════════════════════════════════╗
// ║                                IFP LAYOUT                                ║
// ╚══════════════════════════════════════════════════════════════════════════╝

namespace {

// Must match the FLAG_OLD_LAYOUT used in parseIFPOptions
constexpr unsigned FLAG_OLD_LAYOUT = 1u << 31;

} // namespace

int ICMole::ifpInteractionBit(unsigned int interaction) {
    switch (interaction) {
        case InterType::HYDROPHOBIC:   return 0;  // [0] hydrophobic
        case InterType::ARFACEFACE:    return 1;  // [1] aromatic F-F
        case InterType::AREDGEFACE:    return 2;  // [2] aromatic E-F
        case InterType::HBOND_PROT:    return 3;  // [3] HBond protein
        case InterType::HBOND_LIG:     return 4;  // [4] HBond ligand
        case InterType::IONIC_PROT:    return 5;  // [5] Ionic protein
        case InterType::IONIC_LIG:     return 6;  // [6] Ionic ligand
        case InterType::PICATION:      return 7;  // [7] Pi-cation
        case InterType::METAL:         return 8;  // [8] Metal
        case InterType::WHBOND_PROT:   return 9;  // [9] Weak HBond protein
        case InterType::WHBOND_LIG:    return 10; // [10] Weak HBond ligand

        default:
            return -1;
    }
}

short ICMole::ifpBitsPerResidue(unsigned int activeBits) {
    // "old" 7-bit fingerprint, or 11 bits per residue
    return (activeBits & FLAG_OLD_LAYOUT) != 0u ? 7 : 11;
}

bool ICMole::ifpBitActive(unsigned int activeBits, int bit) {
    // Mask of real interaction bits (0..10), without the layout flag: the
    // 11-bit mask from --all/--basic/...; the bit must also fit the layout
    const unsigned coreBits = activeBits & ~FLAG_OLD_LAYOUT;
    return bit >= 0
        && bit < ifpBitsPerResidue(activeBits)
        && (coreBits & (1u << bit)) != 0u;
}

void Interactions::detectIFPTypes(const unsigned int& activeBits) {
    for (unsigned int type = 0; type < NB_INTTYPE; ++type)
        wInterType[type] = ifpBitActive(activeBits, ifpInteractionBit(type));
}

std::vector<Residu*> ICMole::ifpResidues(const Complex& complex) {
    std::map<int,Residu*> NumtoRes;
    for (ItCRes itR = complex.firstResidu(); itR != complex.lastResidu(); ++itR) {
        Residu *res = *itR;

        if (!res->isUsed() ||
            res->getParent()->getMoleType() == MoleType::LIGAND)
            continue;

        if (Residu::Rules[res->getParent()->getMoleType()][res->getResType()] == MoleType::UNDEFINED ||
            Molecule::Rules[res->getParent()->getMoleType()] == MoleType::UNDEFINED)
            continue;

        NumtoRes.insert(std::pair<int,Residu*>(res->getNum(), res));
    }

    std::vector<Residu*> residues;
    residues.reserve(NumtoRes.size());
    for (const auto& entry : NumtoRes) residues.push_back(entry.second);
    return residues;
}

Residu* ICMole::ifpResidueOf(const InterPoint& interP) {
    // A receptor ring centre (stackings, pi-cation) belongs to the
    // placeholder residue of ring centres: credit the ring's residue
    const Cycle* cyc = interP.Prot_Ref->getParent().getCycleFromCenter(interP.Prot_Ref);
    if (cyc != nullptr)
    {
        return cyc->getAtom(0)->getResidu();
    }
    return interP.Prot_Ref->getResidu();
}

std::string ICMole::ifpResidueLabel(const Residu& residue, short bitsPerResidue) {
    std::ostringstream oss;

    if (residue.getResType() == ResType::STD_AA) {
        bool found = false;
        for (size_t pData = 0; pData < NBAA; ++pData) {
            if (AAcid[pData].name == residue.getName()) {
                oss << AAcid[pData].code << residue.getFNum();
                found = true;
                break;
            }
        }
        if (!found) {
            oss << residue.getName() << residue.getFNum();
        }
    }
    else {
        oss << residue.getName() << residue.getFNum();
    }

    std::string label = "|" + residue.getChainName();

    // spacing: width == bitsPerResidue (7 for old, 11 for new)
    for (int ni = 0; ni < bitsPerResidue - static_cast<int>(oss.str().length()) - 2; ++ni) {
        label += " ";
    }
    return label + oss.str();
}


std::string ICMole::interactionName(unsigned int interaction) {
    switch (interaction) {
        case InterType::HBOND_LIG:   return "HBond_LIG";
        case InterType::HBOND_PROT:  return "HBond_PROT";
        case InterType::IONIC_LIG:   return "Ionic_LIG";
        case InterType::IONIC_PROT:  return "Ionic_PROT";
        case InterType::METAL:       return "Metal_Acceptor";
        case InterType::HYDROPHOBIC: return "Hydrophobic";
        case InterType::ARFACEFACE:  return "Aromatic_Face/Face";
        case InterType::AREDGEFACE:  return "Aromatic_Edge/Face";
        case InterType::PICATION:    return "Pi/Cation";
        case InterType::WHBOND_LIG:  return "Weak_HBond_LIG";
        case InterType::WHBOND_PROT: return "Weak_HBond_PROT";
        default:                     return "Unknown";
    }
}


void Interactions::genIFP(InterResults& interResult, const unsigned int& activeBits) const {

    const short bitsPerResidue = ifpBitsPerResidue(activeBits);
    const std::vector<Residu*> residues = ifpResidues(complex);

    // Position of each residue in the fingerprint (lookup only)
    std::unordered_map<const Residu*, size_t> position;
    for (size_t r = 0; r < residues.size(); ++r) position.emplace(residues[r], r);

    // Length = number of residues * bitsPerResidue
    interResult.IFP = Fingerprint(residues.size() * bitsPerResidue);

    for (const InterPoint& interP : interResult.listInters) {
        if (interP.merged_to != -1) continue;

        const auto found = position.find(ifpResidueOf(interP));
        if (found == position.end()) continue;

        // Type not encoded in our 11 slot scheme, or disabled in this profile
        const int bit = ifpInteractionBit(interP.interaction);
        if (!ifpBitActive(activeBits, bit)) continue;

        interResult.IFP.bitOn(found->second * bitsPerResidue + bit);
    }

    for (const Residu* res : residues) {
        interResult.IFPString += ifpResidueLabel(*res, bitsPerResidue);
    }
}







