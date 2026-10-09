#ifndef SWITCH_H
#define SWITCH_H
#include <array>
#include "ichemo.h"
#include "headers/ICCore/version.h"

#define ICHEM_TOOLS   12

class IChemSwitch
{
    public:

        typedef void (IChemSwitch::*pf1 ) () const;

    private:

        /** @brief A tool: its name on the command line, the method running it, its help */
        struct Tool
        {
            const char* name;
            pf1         run;
            pf1         help;
        };
        /** @brief The tools, in the order of the help */
        static const std::array<Tool, ICHEM_TOOLS> tools;

        /** @brief Index of a tool in tools, -1 when the name is not a tool */
        static int toolIndex(const std::string& name);
        static bool verbose;                  /*!< Verbose mode used for standard output */
        const static std::string possInputs;               /*!< List of possible arguments and options, separated by spaces before AND after */
        std::map<std::string,std::vector<std::string> > Opt_Values;               /*!< List of Options given by the user (before the tool name) */
        std::vector<std::string> Input_Values;             /*!< List of Input parameters given by the user (after the tool name */

        void calcGrim(ICMole::Grim& grim)const;
        void AtomProps() const;
        void helpAtomProps() const;
        void printAtomInfo(const ICMole::Atom& atom) const;
        
        void helpRealign()   const;
        void helpBSAcalc()   const;
        void helpIFP()       const;
        void helpints()      const;
        void helpgrim()      const;
        void helpVolSite()   const;
        void helpPDBConvert() const;
        void helpPatch() const;
        void helpUtils() const;
        void helpFGPS() const;
        void helpScoring() const;

        void realign()   const ;
        void BSAcalc()   const ;
        void IFP()       const ;
        void ints() const ;
        void grim()      const ;
        void volsite()   const ;
        void PDBConversion() const ;
        void patch()   const ;
        void utils() const ;
        void runFGPS() const ;
        void scoring()   const ;
    public:

        IChemSwitch(const int &argc, const std::vector<std::string> &argv) ;
        IChemSwitch(const int& argc, char* argv[]) ;
        void help();
};

#endif // SWITCH_H
