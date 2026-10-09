#ifndef ICCORE_ERROR_H
#define ICCORE_ERROR_H

#include <sstream>
#include <string>

/**
 * @file error.h
 * @brief The error type of IChem, also the legacy ICMole::MoleExcept.
 */
namespace ICCore
{

/**
 * @brief Error with a code, where it was thrown, what happened, and the
 * functions it went through (trace).
 *
 * The code has 7 digits: module, class (2), function (2), error (2). The
 * legacy codes are listed in ICMole/moleexcept.h.
 *   ICMole: 1xxxxxx (Coords 101, Vertex 102, Edge 103, Graph 104, Atom 105,
 *   Bond 106, Molecule 107, Residu 108, Chain 109, Complex 110, Global 111,
 *   Grid 112, GraphMatch 113); ICPars: 2xxxxxx (MoleReader 201); ICCalcs:
 *   3xxxxxx (VolSite 301, Interactions 302, PDBConvert 303); ICCore: 5xxxxxx
 *   (Topology 501, perception 502, entities 503, legacy bridge 504); ICTools:
 *   9xxxxxx (switch 901, BSACalc 903, ints 904, grim 905, IFP 907, IFPscreen
 *   908). Native readers use the codes of the legacy readers they replace.
 *
 * A copy does not keep the trace, as MoleExcept always did.
 */
class Error
{
private:
    unsigned int cause;   /*!< Code of the error */
    std::string  source;  /*!< Where it was thrown (class and function) */
    std::string  data;    /*!< What happened */
    std::string  trace;

public:
    Error(const unsigned int code, const std::string source = "", const std::string data = "")
        : cause(code), source(source), data(data)
    {
        trace += "  ||--> " + source;
        trace += " ";
        trace += "\n";
    }
    Error(const Error& e) : cause(e.cause), source(e.source), data(e.data) {}

    inline unsigned int getCode()                    { return cause; }
    inline std::string  getSource()                  { return source; }
    inline std::string  getData()                    { return data; }
    inline void         setCode(const unsigned int c) { cause = c; }
    inline void         addTrace(std::string s)       { trace += "  ||--> " + s; trace += " "; trace += "\n"; }
    inline std::string  getTrace() const             { return trace; }
    inline std::string  what() const
    {
        std::ostringstream N;
        N << "  Code : " << cause << std::endl
          << "Source : " << source << std::endl
          << "  Data : " << data << std::endl << std::endl
          << " Trace : " << std::endl << trace << std::endl;
        return N.str();
    }
};

}

#endif // ICCORE_ERROR_H
