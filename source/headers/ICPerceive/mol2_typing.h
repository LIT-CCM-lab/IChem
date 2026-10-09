#ifndef ICPERCEIVE_MOL2_TYPING_H
#define ICPERCEIVE_MOL2_TYPING_H

#include "headers/ICCore/perception.h"

/**
 * @file mol2_typing.h
 * @brief Atom properties from the SYBYL MOL2 types and the bonded atoms, as
 * ICMole's Atom::checkMOL2type gives them (ICCore::MOL2_TYPES properties):
 *  - aromatic: "Ar" type;
 *  - hydrophobic: "H" type or aromatic carbon, not bonded to N.4, N.2, O.2,
 *    N.ar, N.1 or N.am, nor (carbon) aromatic-bonded to O.co2, and (carbon)
 *    aromatic-bonded to less than two N.pl3;
 *  - apolar "np", cation "PLUS", anion "MOINS", dummy "NOP";
 *  - metal: Ca Cd Co Cu Fe Mg Mn Ni Zn Na types (and upper case);
 *  - acceptor ("A" types): negative formal charge, oxygen, or nitrogen other
 *    than N.pl3 / N.am / N.4 bonded to no hydrogen; aromatic nitrogen with an
 *    aromatic bond;
 *  - donor ("D" types): N, O or S bonded to a hydrogen;
 *  - weak acceptor: neutral non-aromatic S, F, Cl, Br, I;
 *  - weak donor: carbon bonded to a hydrogen, aromatic or with 2-3 neighbours.
 * Atoms with an unknown type get no property.
 */
namespace ICPerceive
{

class Mol2AtomTyper final : public ICCore::Perceiver
{
public:
    std::string              name()   const override { return "MOL2 atom typing"; }
    ICCore::AnnotationSource source() const override { return ICCore::AnnotationSource::INPUT_TYPE; }

    void perceive(const ICCore::Conformation* reference, const ICCore::PerceptionOptions& options,
                  ICCore::AnnotationWriter& out) const override;

    /** @brief The topology alone */
    bool readsConformation(const ICCore::PerceptionOptions&) const override { return false; }
};

}

#endif // ICPERCEIVE_MOL2_TYPING_H
