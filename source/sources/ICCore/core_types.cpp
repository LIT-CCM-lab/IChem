#include "headers/ICCore/core_types.h"

namespace ICCore
{

std::string_view toString(AnnotationSource source)
{
    switch (source)
    {
    case AnnotationSource::INPUT_NAME:   return "input name";
    case AnnotationSource::INPUT_TYPE:   return "input type";
    case AnnotationSource::CONNECTIVITY: return "connectivity";
    case AnnotationSource::GEOMETRY:     return "geometry";
    case AnnotationSource::TEMPLATE:     return "template";
    }
    return "unknown";
}

std::string_view toString(ResidueClass residueClass)
{
    switch (residueClass)
    {
    case ResidueClass::STANDARD_AMINO_ACID: return "standard amino acid";
    case ResidueClass::MODIFIED_AMINO_ACID: return "modified amino acid";
    case ResidueClass::NUCLEIC:             return "nucleic";
    case ResidueClass::COFACTOR:            return "cofactor";
    case ResidueClass::METAL:               return "metal";
    case ResidueClass::ION:                 return "ion";
    case ResidueClass::WATER:               return "water";
    case ResidueClass::LIGAND:              return "ligand";
    case ResidueClass::PROSTHETIC:          return "prosthetic";
    case ResidueClass::ORGANOMETALLIC:      return "organometallic";
    case ResidueClass::SUGAR:               return "sugar";
    case ResidueClass::UNWANTED:            return "unwanted";
    case ResidueClass::UNKNOWN:             return "unknown";
    }
    return "unknown";
}

std::string_view toString(EntityRole role)
{
    switch (role)
    {
    case EntityRole::RECEPTOR: return "receptor";
    case EntityRole::LIGAND:   return "ligand";
    case EntityRole::OTHER:    return "other";
    }
    return "unknown";
}

}
