#include "headers/ICPerceive/residue_classes.h"

#include <array>
#include <cstdlib>
#include <fstream>
#include <map>
#include <mutex>
#include <set>
#include <string_view>
#include <vector>

#include "headers/ICCore/chem_tables.h"
#include "headers/ICCore/error.h"

using ICCore::ResidueClass;
using ICCore::Error;

namespace ICPerceive
{

namespace
{

/** @brief Tokens separated by runs of tabs (ICMole tokenStr): the first ones in `out`, returns their number */
std::size_t tabTokens(std::string_view line, std::array<std::string_view, 6>& out)
{
    std::size_t count = 0;
    std::string_view::size_type last = line.find_first_not_of('\t', 0);
    std::string_view::size_type pos  = line.find_first_of('\t', last);
    while (pos != std::string_view::npos || last != std::string_view::npos)
    {
        if (count < out.size()) out[count] = line.substr(last, pos - last);
        ++count;
        last = line.find_first_not_of('\t', pos);
        pos  = line.find_first_of('\t', last);
    }
    return count;
}

ResidueClass classOf(std::string_view type)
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
    if (!input.is_open()) throw Error(1100102, "ICPerceive::ResidueDictionary", "Cannot open " + path);

    auto dictionary = std::make_shared<ResidueDictionary>();
    std::string line;
    std::array<std::string_view, 6> t;
    while (std::getline(input, line))
    {
        if (tabTokens(line, t) != 5) continue;
        Entry entry;
        entry.replacement  = t[2] == "/" ? std::string() : std::string(t[2]);
        entry.residueClass = classOf(t[4]);
        // The file is sorted by name: inserted at the end (the first entry of a name is kept)
        dictionary->entries_.emplace_hint(dictionary->entries_.end(), std::string(t[0]), std::move(entry));
    }
    return dictionary;
}

std::shared_ptr<const ResidueDictionary> ResidueDictionary::fromInstallation()
{
    const char* lib = std::getenv("ICHEM_LIB");
    if (lib == nullptr) return nullptr;
    const std::string path = std::string(lib) + "/datas/HETLIST";

    // Read once per process (installation data)
    static std::mutex mutex;
    static std::map<std::string, std::shared_ptr<const ResidueDictionary>> loaded;
    const std::lock_guard<std::mutex> lock(mutex);
    if (const auto it = loaded.find(path); it != loaded.end()) return it->second;
    try
    {
        std::shared_ptr<const ResidueDictionary> dictionary = fromFile(path);
        loaded.emplace(path, dictionary);
        return dictionary;
    }
    catch (Error&)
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
