#ifndef ICCORE_DIAGNOSTICS_H
#define ICCORE_DIAGNOSTICS_H

#include <string>
#include <string_view>
#include <utility>
#include <vector>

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

/**
 * @brief Warnings kept in order, given later to other diagnostics: work done
 * on several threads reports as if done in order
 */
class WarningList final : public Diagnostics
{
public:
    void warning(std::string_view origin, const std::string& message) override
    {
        warnings_.emplace_back(origin, message);
    }

    bool empty() const { return warnings_.empty(); }
    void clear() { warnings_.clear(); }

    /** @brief The warnings, in order, to `to` (nothing when nullptr) */
    void giveTo(Diagnostics* to) const
    {
        if (to == nullptr) return;
        for (const auto& [origin, message] : warnings_) to->warning(origin, message);
    }

private:
    std::vector<std::pair<std::string, std::string>> warnings_;
};

}

#endif // ICCORE_DIAGNOSTICS_H
