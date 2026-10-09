#include "headers/ICTools/switch.h"
#include <sstream>

using namespace std;
using namespace ICMole;



bool IChemSwitch::verbose       =false;
const std::string IChemSwitch::possInputs    =
        " realign BSAcalc IFP grim ints fgps volsite pdbconv patch utils sims scoring \
        -type -name -logf -d_Hb -d_Hyd -d_Io -d_Me -d_Ar -a_H -at_H -a_ArFF -at_ArFF -a_ArEF -at_ArEF --enf --noMerge --d\
        -boxStep -name \
        -step -boxS -b -n -nPTS -l -p -pha -phaC -phaP --weight --tol --outpoutsite --cofactor --dna --solvent --ligand  --hydrogen --svm --desc -drog \
        --wMOL2 --wUnDrug --HARMSIZE  --MSEMET --CSECYS --MOVHET --ALTATM --NUMATM --UPDMAS --process \
        --BONDSE --CLNUNW --MOL2TY --SPLITM -SelChain --noLig --SELWAT --SELLIG --TOMOL2 --RESTYP \
        -mutant -bornes -c -c1 -c2 -n \
        --wInts --small --binary -metric";

const std::array<IChemSwitch::Tool, ICHEM_TOOLS> IChemSwitch::tools = {{
    {"realign",   &IChemSwitch::realign,       &IChemSwitch::helpRealign},
    {"BSAcalc",   &IChemSwitch::BSAcalc,       &IChemSwitch::helpBSAcalc},
    {"IFP",       &IChemSwitch::IFP,           &IChemSwitch::helpIFP},
    {"ints",      &IChemSwitch::ints,          &IChemSwitch::helpints},
    {"grim",      &IChemSwitch::grim,          &IChemSwitch::helpgrim},
    {"volsite",   &IChemSwitch::volsite,       &IChemSwitch::helpVolSite},
    {"pdbconv",   &IChemSwitch::PDBConversion, &IChemSwitch::helpPDBConvert},
    {"patch",     &IChemSwitch::patch,         &IChemSwitch::helpPatch},
    {"utils",     &IChemSwitch::utils,         &IChemSwitch::helpUtils},
    {"sims",      &IChemSwitch::runFGPS,       &IChemSwitch::helpFGPS},
    {"scoring",   &IChemSwitch::scoring,       &IChemSwitch::helpScoring},
    {"AtomProps", &IChemSwitch::AtomProps,     &IChemSwitch::helpAtomProps},
}};

int IChemSwitch::toolIndex(const std::string& name)
{
    for (std::size_t t = 0; t < tools.size(); ++t)
        if (name == tools[t].name) return static_cast<int>(t);
    return -1;
}


IChemSwitch::IChemSwitch(const int& argc, char *argv[]) 
{
    if (argc == 1) {help();return;}

    // Global aromaticity model: reset on every invocation (-F batch mode reuses
    // the process), --oldAro switches back to the legacy bond-count rules.
    Molecule::setAromaticityMode(AromaticityMode::SP2_PLANAR);

    int TaskType=-1;
    std::string tmpStr,tmpStr2;bool opts=true;
    vector<string> options;
    for (int i=1; i < argc; i++)
    {

        tmpStr = argv[i];
        if (!opts) {Input_Values.push_back(tmpStr); continue;}
        // Boolean option :
        if (tmpStr.substr(0,2)=="--")
        {
            if (tmpStr =="--verb") {verbose=true;continue;}
            if (tmpStr =="--oldAro")
            {
                Molecule::setAromaticityMode(AromaticityMode::BOND_COUNT);
                continue;
            }
            options.clear();
            options.push_back("TRUE");
            Opt_Values.insert(pair<string,vector<string> >(tmpStr,options));
        }
        else if (tmpStr.substr(0,1)=="-")
        {

            if (i+1 ==argc)
                throw MoleExcept(9010102,
                                 "IChem::CONSTRUCTOR",
                                 "No value given for "+tmpStr);
            tmpStr2 = argv[i+1];

            if (possInputs.find(" "+tmpStr2+" ") != string::npos)
                throw MoleExcept(9010103,
                                 "IChem::CONSTRUCTOR",
                                 "No value given for "+tmpStr);
            else if (tmpStr == "-debug")
            {

                vector<string> tokens;
                tokenStr(tmpStr2,tokens,"-");
                continue;
            }
            else
            {
                options.clear();
                while(tmpStr2.substr(0,1) != "-" &&
                      i+2!=argc &&
                      toolIndex(tmpStr2) < 0)
                {
                    options.push_back(tmpStr2);
                    i++;
                    tmpStr2=argv[i+1];
                }
                i--;
                Opt_Values.insert(pair<string,vector<string> >(tmpStr,options));
            }
            i++;
        }
        else
        {
            if (toolIndex(tmpStr) >= 0)
            {
                TaskType = toolIndex(tmpStr);
                opts=false;
            }
            else {
                std::ostringstream oss;
                oss << "Unknown option or misplaced token before tool name: '" << tmpStr << "'";
                throw MoleExcept(9010106, "IChem::CONSTRUCTOR", oss.str());
            }
        }


    }

    if (verbose)
    {
        for (std::map<std::string,vector<std::string> >::iterator
             it = Opt_Values.begin();
             it != Opt_Values.end();
             it++)
        {
            cout << "OPTION : "<< (*it).first ;
            for (vector<string>::iterator
                 it2= (*it).second.begin();
                 it2 != (*it).second.end();
                 it2++) cout <<"\t"<< (*it2)<<endl;
        }
        cout << "TASKTYP : "<< TaskType<<endl;
        for (std::vector<string>::iterator
             it = Input_Values.begin();
             it != Input_Values.end();
             it++)
        {
            cout << "INPUT : "<< (*it)<<endl;
        }
    }

    if (TaskType == -1)
    {
        if (!Input_Values.empty()|| !Opt_Values.empty()){ throw MoleExcept(9010104,
                                                                           "IChem::CONSTRUCTOR",
                                                                           "No running type given (tool missing)");
        }
        else
        {help();return;}
    }
    try{
        (this->*tools[TaskType].run)();

    }
    catch (MoleExcept &e){throw;}
    catch (exception &e){throw;}



}
IChemSwitch::IChemSwitch(const int &argc,const std::vector<std::string>& argv) 
{
    if (argc == 1) {help();return;}

    // Global aromaticity model: reset on every invocation (-F batch mode reuses
    // the process), --oldAro switches back to the legacy bond-count rules.
    Molecule::setAromaticityMode(AromaticityMode::SP2_PLANAR);

    int TaskType=-1;
    std::string tmpStr,tmpStr2;bool opts=true;
    vector<string> options;
    for (int i=0; i < argc; i++)
    {

        tmpStr = argv[i];
        if (!opts) {Input_Values.push_back(tmpStr); continue;}
        // Boolean option :
        if (tmpStr.substr(0,2)=="--")
        {
            if (tmpStr =="--verb") {verbose=true;continue;}
            if (tmpStr =="--oldAro")
            {
                Molecule::setAromaticityMode(AromaticityMode::BOND_COUNT);
                continue;
            }
            options.clear();
            options.push_back("TRUE");
            Opt_Values.insert(pair<string,vector<string> >(tmpStr,options));
        }
        else if (tmpStr.substr(0,1)=="-")
        {

            if (i+1 == argc)
                throw MoleExcept(9010102,
                                 "IChem::CONSTRUCTOR",
                                 "No value given for "+tmpStr);
            tmpStr2 = argv[i+1];

            if (possInputs.find(" "+tmpStr2+" ") != string::npos)
                throw MoleExcept(9010103,
                                 "IChem::CONSTRUCTOR",
                                 "No value given for "+tmpStr);
            else if (tmpStr == "-debug")
            {

                vector<string> tokens;
                tokenStr(tmpStr2,tokens,"-");
                continue;
            }
            else
            {
                options.clear();
                while(tmpStr2.substr(0,1) != "-" &&
                      i+1!=argc &&
                      toolIndex(tmpStr2) < 0)
                {
                    options.push_back(tmpStr2);
                    i++;
                    tmpStr2=argv[i+1];
                }
                i--;
                Opt_Values.insert(pair<string,vector<string> >(tmpStr,options));
            }
            i++;
        }
        else
        {
            if (toolIndex(tmpStr) >= 0)
            {
                TaskType = toolIndex(tmpStr);
                opts=false;
            }
            else {
                std::ostringstream oss;
                oss << "Unknown option or misplaced token before tool name: '" << tmpStr << "'";
                throw MoleExcept(9010106, "IChem::CONSTRUCTOR", oss.str());
            }
        }


    }

    if (verbose)
    {
        for (std::map<std::string,vector<std::string> >::iterator
             it = Opt_Values.begin();
             it != Opt_Values.end();
             it++)
        {
            cout << "OPTION : "<< (*it).first ;
            for (vector<string>::iterator
                 it2= (*it).second.begin();
                 it2 != (*it).second.end();
                 it2++) cout <<"\t"<< (*it2)<<endl;
        }
        cout << "TASKTYP : "<< TaskType<<endl;
        for (std::vector<string>::iterator
             it = Input_Values.begin();
             it != Input_Values.end();
             it++)
        {
            cout << "INPUT : "<< (*it)<<endl;
        }
    }

    if (TaskType == -1)
    {
        if (!Input_Values.empty()|| !Opt_Values.empty()){ throw MoleExcept(9010104,
                                                                           "IChem::CONSTRUCTOR",
                                                                           "No running type given");
        }
        else
        {help();return;}
    }
    try{
        (this->*tools[TaskType].run)();

    }
    catch (MoleExcept &e){throw;}
    catch (exception &e){throw;}



}


void IChemSwitch::help()
{
    cout << "IChem Version : " << ICHEM_VERSION <<endl;
    cout << "Date : " << ICHEM_RELEASE << endl<<endl;
    cout << "Global options (before the tool name):" << endl
         << "  --verb     Verbose output" << endl
         << "  --oldAro   Legacy ring aromaticity perception (ring double/aromatic" << endl
         << "             bond count). Default: all ring atoms sp2 AND ring planar" << endl
         << endl;
    for (const Tool& tool : tools) (this->*tool.help)();
}
