#ifndef ICCORE_DIAGNOSTICS_H
#define ICCORE_DIAGNOSTICS_H

#include <string>
#include <string_view>

namespace ICCore
{

/**
 * @brief Receives the warnings of readers and perceivers (unknown atom type,
 * residue name missing from the dictionary...). Nothing is printed by the
 * readers themselves: the caller decides where warnings go.
 */
class Diagnostics
{
public:
    virtual ~Diagnostics() = default;

    /** @param origin What found it ("MOL2 reader", "residue classes"...) */
    virtual void warning(std::string_view origin, const std::string& message) = 0;
};

}

#endif // ICCORE_DIAGNOSTICS_H
