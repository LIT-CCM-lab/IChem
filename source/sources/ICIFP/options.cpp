#include "headers/ICIFP/options.h"
#include "headers/ICCore/error.h"

#include <sstream>
#include <cctype>
#include <cstdlib>


using namespace std;
using ICCore::Error;

namespace ICIFP {

short bitsPerResidue(unsigned bitMask) {
    if ((bitMask & OLD_LAYOUT_FLAG) != 0u) return 7;
    return (bitMask & HALOGEN_BITS) != 0u ? 13 : 11;
}

bool bitActive(unsigned bitMask, int bit) {
    const unsigned interactionBits = bitMask & ~OLD_LAYOUT_FLAG;
    return bit >= 0 && bit < bitsPerResidue(bitMask) && (interactionBits & (1u << bit)) != 0u;
}

ICInteract::StackMerge parseStackMerge(const std::string& value) {
    if (value == "center")  return ICInteract::StackMerge::CENTER;
    if (value == "closest") return ICInteract::StackMerge::CLOSEST;
    if (value == "noMerge") return ICInteract::StackMerge::NONE;
    throw Error(3020102, "Interactions::parseStackMerge",
                     "-mergeStack value must be 'closest' or 'noMerge' (default: center), got '" + value + "'");
}

// Numeric parser
static double parseIFPNumeric(const std::string& value, const std::string& optName) {
    
    if (value.empty()) {
        std::ostringstream oss;
        oss << "Option " << optName << " requires a numeric value";
        throw Error(9020101, "IChem::IFP", oss.str());
    }

    std::size_t i = 0;
    const std::size_t n = value.size();

    // Optional leading sign
    if (value[i] == '+' || value[i] == '-') {
        ++i;
        if (i == n) {
            std::ostringstream oss;
            oss << "Option " << optName << " has an invalid numeric value: " << value;
            throw Error(9020101, "IChem::IFP", oss.str());
        }
    }

    bool hasDigitsBeforeDot = false;
    while (i < n && std::isdigit(static_cast<unsigned char>(value[i]))) {
        hasDigitsBeforeDot = true;
        ++i;
    }

    if (!hasDigitsBeforeDot) {
        std::ostringstream oss;
        oss << "Option " << optName << " has an invalid numeric value (expected digits before decimal point): " << value;
        throw Error(9020101, "IChem::IFP", oss.str());
    }

    int  decCount = 0;

    if (i < n && value[i] == '.') {
        ++i;

        while (i < n && std::isdigit(static_cast<unsigned char>(value[i])) && decCount < 3) {
            ++decCount;
            ++i;
        }

        if (decCount == 0) {
            std::ostringstream oss;
            oss << "Option " << optName << " has an invalid numeric value (expected digits after decimal point): " << value;
            throw Error(9020101, "IChem::IFP", oss.str());
        }

        if (i < n && std::isdigit(static_cast<unsigned char>(value[i]))) {
            std::ostringstream oss;
            oss << "Option " << optName << " accepts at most 3 digits after the decimal point: " << value;
            throw Error(9020101, "IChem::IFP", oss.str());
        }
    }

    if (i != n) {
        std::ostringstream oss;
        oss << "Option " << optName << " has an invalid numeric value: " << value;
        throw Error(9020101, "IChem::IFP", oss.str());
    }

    return std::stod(value);
}

// Parse options
IFPOptions parseIFPOptions(const OptionMap& optionsValues) {
    
    IFPOptions options;

    enum class Profile {
        None,
        Basic,
        All,
        WeakH,
        PiCat,
        Metal,
        XBond,
        Old
    };

    Profile profile = Profile::None;

    auto selectProfile = [&](Profile p, const std::string& name) {
        if (profile != Profile::None) {
            throw Error(9020101, "IChem::IFP", "Options --all, --weakh, --picat, --metal, --xbond, --basic and --old are mutually exclusive");
        }
        profile = p;
        options.profileName = name.substr(2);
    };

    for (const auto& keyvalue : optionsValues) {
        const std::string& key = keyvalue.first;
        const auto& vals = keyvalue.second;
        const bool hasValue = !vals.empty();
        const std::string value = hasValue ? vals.front() : std::string{};

        // Generic options
        if (key == "-name") {
            if (!hasValue || value.empty()) {
                throw Error(9020101, "IChem::IFP", "Option -name requires a non-empty value");
            }
            options.fingerprintName = value;
        }
        else if (key == "--solvent") {
            options.includeSolvent  = false;
        }
        else if (key == "--cofactor") {
            options.includeCofactor = false;
        }
        else if (key == "--newH") {
            options.oldHydrophobic  = false;
        }
        else if (key == "--raw") {
            options.rawInteractions = true;
        }
        else if (key == "-mergeStack") {
            if (!hasValue) {
                throw Error(9020101, "IChem::IFP", "Option -mergeStack requires a value: closest or noMerge");
            }
            options.stackMerge = parseStackMerge(value);
            options.stackMergeGiven = true;
        }
        else if (key == "-threads") {
            char* end = nullptr;
            const long n = std::strtol(value.c_str(), &end, 10);
            if (value.empty() || *end != '\0' || n < 0 || n > 4096) {
                throw Error(9020101, "IChem::IFP", "Option -threads requires a number of threads (0: all cores)");
            }
            options.threads = static_cast<unsigned>(n);
        }
        else if (key == "-multi") {
            if (value == "cross") {
                options.pairing = Pairing::CROSS;
            }
            else if (value == "paired") {
                options.pairing = Pairing::PAIRED;
            }
            else {
                throw Error(9020101, "IChem::IFP", "Option -multi requires a value: cross or paired");
            }
            options.pairingGiven = true;
        }

        // Profiles
        else if (key == "--all") {
            selectProfile(Profile::All, key);
        }
        else if (key == "--weakh") {
            selectProfile(Profile::WeakH, key);
        }
        else if (key == "--picat") {
            selectProfile(Profile::PiCat, key);
        }
        else if (key == "--metal") {
            selectProfile(Profile::Metal, key);
        }
        else if (key == "--xbond") {
            selectProfile(Profile::XBond, key);
        }
        else if (key == "--basic") {
            selectProfile(Profile::Basic, key);
        }
        else if (key == "--old") {
            selectProfile(Profile::Old, key);
        }

        // Max distances
        else if (key == "-D_Hb") {
            options.overrides.has_D_Hb = true;
            options.overrides.D_Hb = parseIFPNumeric(value, key);
        }
        else if (key == "-D_Hyd") {
            options.overrides.has_D_Hyd = true;
            options.overrides.D_Hyd = parseIFPNumeric(value, key);
        }
        else if (key == "-D_Io") {
            options.overrides.has_D_Io = true;
            options.overrides.D_Io = parseIFPNumeric(value, key);
        }
        else if (key == "-D_Me") {
            options.overrides.has_D_Me = true;
            options.overrides.D_Me = parseIFPNumeric(value, key);
        }
        else if (key == "-D_Ar") {
            options.overrides.has_D_Ar = true;
            options.overrides.D_Ar = parseIFPNumeric(value, key);
        }
        else if (key == "-D_Pic") {
            options.overrides.has_D_Pic = true;
            options.overrides.D_Pic = parseIFPNumeric(value, key);
        }
        else if (key == "-D_WHb") {
            options.overrides.has_D_WHb = true;
            options.overrides.D_WHb = parseIFPNumeric(value, key);
        }
        else if (key == "-D_Xb") {
            options.overrides.has_D_Xb = true;
            options.overrides.D_Xb = parseIFPNumeric(value, key);
        }
        else if (key == "-D_Xpi") {
            options.overrides.has_D_Xpi = true;
            options.overrides.D_Xpi = parseIFPNumeric(value, key);
        }

        // Min distances
        else if (key == "-d_Hb") {
            options.overrides.has_d_Hb = true;
            options.overrides.d_Hb = parseIFPNumeric(value, key);
        }
        else if (key == "-d_Hyd") {
            options.overrides.has_d_Hyd = true;
            options.overrides.d_Hyd = parseIFPNumeric(value, key);
        }
        else if (key == "-d_Io") {
            options.overrides.has_d_Io = true;
            options.overrides.d_Io = parseIFPNumeric(value, key);
        }
        else if (key == "-d_Me") {
            options.overrides.has_d_Me = true;
            options.overrides.d_Me = parseIFPNumeric(value, key);
        }
        else if (key == "-d_Ar") {
            options.overrides.has_d_Ar = true;
            options.overrides.d_Ar = parseIFPNumeric(value, key);
        }
        else if (key == "-d_Pic") {
            options.overrides.has_d_Pic = true;
            options.overrides.d_Pic = parseIFPNumeric(value, key);
        }
        else if (key == "-d_WHb") {
            options.overrides.has_d_WHb = true;
            options.overrides.d_WHb = parseIFPNumeric(value, key);
        }
        else if (key == "-d_Xb") {
            options.overrides.has_d_Xb = true;
            options.overrides.d_Xb = parseIFPNumeric(value, key);
        }
        else if (key == "-d_Xpi") {
            options.overrides.has_d_Xpi = true;
            options.overrides.d_Xpi = parseIFPNumeric(value, key);
        }

        // Angles
        else if (key == "-a_H") {
            options.overrides.has_a_H = true;
            options.overrides.a_H = parseIFPNumeric(value, key);
        }
        else if (key == "-at_H") {
            options.overrides.has_at_H = true;
            options.overrides.at_H = parseIFPNumeric(value, key);
        }
        else if (key == "-a_ArFF") {
            options.overrides.has_a_ArFF = true;
            options.overrides.a_ArFF = parseIFPNumeric(value, key);
        }
        else if (key == "-at_ArFF") {
            options.overrides.has_at_ArFF = true;
            options.overrides.at_ArFF = parseIFPNumeric(value, key);
        }
        else if (key == "-a_ArEF") {
            options.overrides.has_a_ArEF = true;
            options.overrides.a_ArEF = parseIFPNumeric(value, key);
        }
        else if (key == "-at_ArEF") {
            options.overrides.has_at_ArEF = true;
            options.overrides.at_ArEF = parseIFPNumeric(value, key);
        }
        else if (key == "-a_Pic") {
            options.overrides.has_a_Pic = true;
            options.overrides.a_Pic = parseIFPNumeric(value, key);
        }
        else if (key == "-at_Pic") {
            options.overrides.has_at_Pic = true;
            options.overrides.at_Pic = parseIFPNumeric(value, key);
        }
        else if (key == "-a_Xd") {
            options.overrides.has_a_Xd = true;
            options.overrides.a_Xd = parseIFPNumeric(value, key);
        }
        else if (key == "-at_Xd") {
            options.overrides.has_at_Xd = true;
            options.overrides.at_Xd = parseIFPNumeric(value, key);
        }
        else if (key == "-a_Xa") {
            options.overrides.has_a_Xa = true;
            options.overrides.a_Xa = parseIFPNumeric(value, key);
        }
        else if (key == "-at_Xa") {
            options.overrides.has_at_Xa = true;
            options.overrides.at_Xa = parseIFPNumeric(value, key);
        }

        // Unknown
        else {
            std::ostringstream oss;
            oss << "Unknown IFP option: " << key
                << ". Allowed options include: "
                << "--all, --basic, --weakh, --picat, --metal, --xbond, --old, "
                << "--solvent, --cofactor, --newH, --raw, -mergeStack, -multi, -threads, "
                << "-name, -D_*, -d_*, -a_*, -at_*";
            throw Error(9020101, "IChem::IFP", oss.str());
        }
    }

    // Bitmask
    constexpr unsigned BIT_HYDRO   = 1u << 0;
    constexpr unsigned BIT_AR_FF   = 1u << 1;
    constexpr unsigned BIT_AR_EF   = 1u << 2;
    constexpr unsigned BIT_HB_P    = 1u << 3;
    constexpr unsigned BIT_HB_L    = 1u << 4;
    constexpr unsigned BIT_ION_P   = 1u << 5;
    constexpr unsigned BIT_ION_L   = 1u << 6;
    constexpr unsigned BIT_PIC     = 1u << 7;
    constexpr unsigned BIT_METAL   = 1u << 8;
    constexpr unsigned BIT_WH_P    = 1u << 9;
    constexpr unsigned BIT_WH_L    = 1u << 10;
    constexpr unsigned BIT_XB      = 1u << 11;
    constexpr unsigned BIT_XPI     = 1u << 12;

    constexpr unsigned MASK_BASE   = BIT_HYDRO | BIT_AR_FF | BIT_AR_EF
                                   | BIT_HB_P  | BIT_HB_L
                                   | BIT_ION_P | BIT_ION_L;

    constexpr unsigned MASK_WEAKH  = BIT_WH_P | BIT_WH_L;
    constexpr unsigned MASK_PIC    = BIT_PIC;
    constexpr unsigned MASK_METAL  = BIT_METAL;
    constexpr unsigned MASK_XBOND  = BIT_XB | BIT_XPI;
    constexpr unsigned MASK_ALL    = MASK_BASE | MASK_PIC | MASK_METAL | MASK_WEAKH | MASK_XBOND;
    static_assert(MASK_XBOND == HALOGEN_BITS);


    switch (profile) {
        case Profile::None:
            throw Error(9020101, "IChem::IFP", "You must specify one of --all, --basic, --weakh, --picat, --metal, --xbond or --old");
        case Profile::Basic:
            options.bitMask = MASK_BASE;
            break;
        case Profile::All:
            options.bitMask = MASK_ALL;
            break;
        case Profile::WeakH:
            options.bitMask = MASK_WEAKH;
            break;
        case Profile::PiCat:
            options.bitMask = MASK_PIC;
            break;
        case Profile::Metal:
            options.bitMask = MASK_METAL;
            break;
        case Profile::XBond:
            options.bitMask = MASK_XBOND;
            break;
        case Profile::Old:
            options.bitMask = MASK_BASE | OLD_LAYOUT_FLAG;
            break;
    }

    // min/max consistency checks
    auto checkInterval = [&](bool hasMin, double minVal,
                             bool hasMax, double maxVal,
                             const char* label)
    {
        if (hasMin && hasMax && minVal > maxVal) {
            std::ostringstream oss;
            oss << "For " << label
                << " minimal distance (" << minVal
                << ") is greater than maximal distance (" << maxVal << ")";
            throw Error(9020101, "IChem::IFP", oss.str());
        }
    };

    checkInterval(options.overrides.has_d_Hb,  options.overrides.d_Hb,
                  options.overrides.has_D_Hb,  options.overrides.D_Hb,
                  "H-bond (-d_Hb / -D_Hb)");

    checkInterval(options.overrides.has_d_Hyd, options.overrides.d_Hyd,
                  options.overrides.has_D_Hyd, options.overrides.D_Hyd,
                  "Hydrophobic (-d_Hyd / -D_Hyd)");

    checkInterval(options.overrides.has_d_Io,  options.overrides.d_Io,
                  options.overrides.has_D_Io,  options.overrides.D_Io,
                  "Ionic (-d_Io / -D_Io)");

    checkInterval(options.overrides.has_d_Me,  options.overrides.d_Me,
                  options.overrides.has_D_Me,  options.overrides.D_Me,
                  "Metal (-d_Me / -D_Me)");

    checkInterval(options.overrides.has_d_Ar,  options.overrides.d_Ar,
                  options.overrides.has_D_Ar,  options.overrides.D_Ar,
                  "Aromatic (-d_Ar / -D_Ar)");

    checkInterval(options.overrides.has_d_Pic, options.overrides.d_Pic,
                  options.overrides.has_D_Pic, options.overrides.D_Pic,
                  "Aromatic (-d_Pic / -D_Pic)");

    checkInterval(options.overrides.has_d_WHb,  options.overrides.d_WHb,
                  options.overrides.has_D_WHb,  options.overrides.D_WHb,
                  "Weak H-bond (-d_WHb / -D_WHb)");

    checkInterval(options.overrides.has_d_Xb,  options.overrides.d_Xb,
                  options.overrides.has_D_Xb,  options.overrides.D_Xb,
                  "Halogen bond (-d_Xb / -D_Xb)");

    checkInterval(options.overrides.has_d_Xpi, options.overrides.d_Xpi,
                  options.overrides.has_D_Xpi, options.overrides.D_Xpi,
                  "Halogen-pi (-d_Xpi / -D_Xpi)");

    return options;
}

} // namespace ICIFP
