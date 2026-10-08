#include "headers/ICPerceive/residue_classes.h"

#include <cstdlib>
#include <fstream>
#include <set>
#include <vector>

#include "headers/ICCore/chem_tables.h"
#include "headers/ICMole/moleexcept.h"

using ICCore::ResidueClass;
using ICMole::MoleExcept;

namespace ICPerceive
{

namespace
{

/** @brief Tokens separated by runs of tabs (ICMole tokenStr) */
std::vector<std::string> tabTokens(const std::string& line)
{
    std::vector<std::string> out;
    std::string::size_type last = line.find_first_not_of('\t', 0);
    std::string::size_type pos  = line.find_first_of('\t', last);
    while (pos != std::string::npos || last != std::string::npos)
    {
        out.push_back(line.substr(last, pos - last));
        last = line.find_first_not_of('\t', pos);
        pos  = line.find_first_of('\t', last);
    }
    return out;
}

ResidueClass classOf(const std::string& type)
{
    if (type == "STD_AA")     return ResidueClass::STANDARD_AMINO_ACID;
    if (type == "MOD_AA")     return ResidueClass::MODIFIED_AMINO_ACID;
    if (type == "COFACTOR")   return ResidueClass::COFACTOR;
    if (type == "METAL")      return ResidueClass::METAL;
    if (type == "WATER")      return ResidueClass::WATER;
    if (type == "ION")        return ResidueClass::ION;
    if (type == "LIGAND")     return ResidueClass::LIGAND;
    if (type == "PROSTHETIC") return ResidueClass::PROSTHETIC;
    if (type == "ORGANOMET")  return ResidueClass::ORGANOMETALLIC;
    if (type == "SUGAR")      return ResidueClass::SUGAR;
    if (type == "UNWANTED")   return ResidueClass::UNWANTED;
    if (type == "NUCLEIC")    return ResidueClass::NUCLEIC;
    return ResidueClass::UNKNOWN;
}

}

std::shared_ptr<const ResidueDictionary> ResidueDictionary::fromFile(const std::string& path)
{
    std::ifstream input(path);
    if (!input.is_open()) throw MoleExcept(1100102, "ICPerceive::ResidueDictionary", "Cannot open " + path);

    auto dictionary = std::make_shared<ResidueDictionary>();
    std::string line;
    while (std::getline(input, line))
    {
        const std::vector<std::string> t = tabTokens(line);
        if (t.size() != 5) continue;
        Entry entry;
        entry.replacement  = t[2] == "/" ? "" : t[2];
        entry.residueClass = classOf(t[4]);
        dictionary->entries_.emplace(t[0], std::move(entry));
    }
    return dictionary;
}

std::shared_ptr<const ResidueDictionary> ResidueDictionary::fromInstallation()
{
    const char* lib = std::getenv("ICHEM_LIB");
    if (lib == nullptr) return nullptr;
    try
    {
        return fromFile(std::string(lib) + "/datas/HETLIST");
    }
    catch (MoleExcept&)
    {
        return nullptr;
    }
}

const ResidueDictionary::Entry* ResidueDictionary::find(const std::string& name) const
{
    const auto it = entries_.find(name);
    return it != entries_.end() ? &it->second : nullptr;
}

void ResidueClassifier::perceive(const ICCore::Conformation*, const ICCore::PerceptionOptions&,
                                 ICCore::AnnotationWriter& out) const
{
    const ICCore::Topology& top = out.topology();
    std::set<std::string> reported;

    for (ICCore::ResidueIndex r = 0; r < top.numResidues(); ++r)
    {
        const ICCore::Residue& residue = top.residue(r);
        if (residue.placeholder) continue;

        ResidueClass residueClass = ResidueClass::UNKNOWN;
        if (dictionary_ == nullptr)
        {
            for (const ICCore::AminoAcidEntry& aa : ICCore::AMINO_ACIDS)
                if (aa.name == residue.name)
                {
                    residueClass = aa.residueClass;
                    break;
                }
        }
        else if (const ResidueDictionary::Entry* entry = dictionary_->find(residue.name))
        {
            residueClass = entry->residueClass;
            if (!entry->replacement.empty())
            {
                if (const ResidueDictionary::Entry* replacement = dictionary_->find(entry->replacement))
                    residueClass = replacement->residueClass;
                else if (diagnostics_ != nullptr && reported.insert(residue.name).second)
                    diagnostics_->warning("residue classes", "no entry for " + entry->replacement
                                                             + ", the replacement of residue " + residue.name);
            }
        }
        else if (diagnostics_ != nullptr && reported.insert(residue.name).second)
        {
            diagnostics_->warning("residue classes", "residue " + residue.name + " " + std::to_string(residue.number) + "-"
                                                     + top.chainName(residue.chain) + " is not in the dictionary (class unknown)");
        }
        out.setResidueClass(r, residueClass, ICCore::AnnotationSource::INPUT_NAME);
    }
}

}
