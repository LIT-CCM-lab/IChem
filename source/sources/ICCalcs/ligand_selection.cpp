#include "headers/ICCalcs/ligand_selection.h"

#include "headers/ICMole/bond.h"
#include "headers/ICMole/box.h"
#include "headers/ICMole/cycle.h"
#include "headers/ICPars/molewriter.h"
#include "headers/ICCalcs/volsite.h"

using namespace std;
using namespace ICMole;

namespace
{

template <class IT,class BA> double calcMoleSmallDist(const IT& ref, const BA& comp, const double& best_dist, const bool& wHydrogen=false)
{
    double bestDist=1000;
    const size_t nRefAtm=ref.numAtom();
    const size_t nCompAtm=comp.numAtom();

    for (size_t iRef = 0; iRef < nRefAtm; ++iRef)
    {
        const Atom& atomRef = ref.getAtom(iRef);
        if (atomRef.isHydrogen() && !wHydrogen)continue;
        for (size_t iComp = 0; iComp < nCompAtm; ++iComp)
        {
            const Atom& atomComp = comp.getAtom(iComp);
            if (atomComp.isHydrogen() && !wHydrogen)continue;
            const double dist=atomRef.fixpos.calcDist(atomComp.fixpos,bestDist+0.1);
            if (dist < bestDist)
            {
                bestDist = dist;
                if (bestDist <= best_dist) return bestDist;
            }

        }
    }
    return bestDist;
}


template<class BA> bool calcSmallDist(Complex& complex, const Molecule& ref, const BA& comp, const double& best_dist, const bool& wHydrogen=false)
{
    double bestDist=1000;
    const size_t nRefAtm=ref.numAtom();
    const size_t nCompAtm=comp.numAtom();
    AtomList listadjacent,listfulladjacent;
    bool useGrid=false;
    Grid *grid=(Grid*)NULL;

    grid=&complex.getGrid(0);
    useGrid=true;




    for (size_t iRef = 0; iRef < nRefAtm; ++iRef)
    {
        const Atom& atomRef = ref.getAtom(iRef);
        if (atomRef.isHydrogen() && !wHydrogen)continue;
        if (useGrid && atomRef.getBox(grid) !=(Box*)NULL)
        {
            grid->getAdjacentAtoms(listadjacent,atomRef,best_dist,wHydrogen);
            listfulladjacent.insert(listfulladjacent.end(),listadjacent.begin(),listadjacent.end());
        }
        else
        {
            for (size_t iComp = 0; iComp < nCompAtm; ++iComp)
            {
                const Atom& atomComp = comp.getAtom(iComp);
                if (atomComp.isHydrogen() && !wHydrogen)continue;
                const double dist=atomRef.fixpos.calcDist(atomComp.fixpos,bestDist+0.1);
                if (dist < bestDist)
                {
                    bestDist = dist;
                    if (bestDist <= best_dist) return true;
                }

            }
        }
    }
    sortAndUnique(listfulladjacent);
    for (size_t iComp = 0; iComp < nCompAtm; ++iComp)
    {
        const Atom& atomComp = comp.getAtom(iComp);
        if (atomComp.isHydrogen() && !wHydrogen)continue;
        if (find(listfulladjacent.begin(),listfulladjacent.end(),&atomComp)==listfulladjacent.end())continue;
        return true;
    }

    return false;
}

}

void selectLigand(Complex& complex, const std::string& PDB_DIR, const ResiduList& failedRes,const AtomList& failedAtm, const std::string &verbose, const bool &wUnDrugg)
{
    const bool wVerbose= !verbose.empty();
    if (wVerbose) cout << verbose<<"START"<<endl;


    // Listing all cofactor and ligand:
    MoleList List_Poten_Lig;
    Molecule *tempMole=(Molecule*)NULL;
    vector<std::string> chainnames;
    const size_t nMole = complex.getNumMolecule();

    // We first list ligand molecule:
    for (size_t iMole=0; iMole < nMole;++iMole)
    {
        Molecule &mole = complex.getMoleAtPos(iMole);
        for (size_t iCh=0; iCh < mole.numChains();++iCh) chainnames.push_back(mole.getChain(iCh).getName());
        if (mole.getMoleType()==MoleType::PROTEIN) tempMole=&mole;
        if (mole.getMoleType() != MoleType::LIGAND) continue;
        List_Poten_Lig.push_back(&mole);


    }
    // AND THEN COFACTORS !!!
    for (size_t iMole=0; iMole < nMole;++iMole)
    {
        Molecule &mole = complex.getMoleAtPos(iMole);
        if (mole.getMoleType() != MoleType::COFACTOR) continue;
        List_Poten_Lig.push_back(&mole);
    }
    if (tempMole==(Molecule*)NULL) return;

    Molecule& protein=*tempMole;


    // Since the structure is exploded into multiple molecules,
    // to be sure that we don't miss any chain, we have listed them above
    // and now we make the unique
    sortAndUnique(chainnames);
    const size_t nChain = chainnames.size();
    vector<bool> chainsallowed(nChain,false);




    /////////////////////////////////////////////////////////////////////////////
    /////////////////////////////////////////////////////////////////////////////
    //////////////////////////// INITIALIZE VARIABLES ///////////////////////////
    /////////////////////////////////////////////////////////////////////////////
    /////////////////////////////////////////////////////////////////////////////

    bool            ResAllowed=false,MoleAllowed=false,
            isCof=false;
    unsigned int    NSITE=0;       // Iterator for ligand ID.

    ostringstream   ligOutput;
    map<string,double> PercPres;

    size_t NCavAll=0;
    size_t bestICav=100000;
    double bestCavRecov=0,
            bestLigRecov=0;

    unsigned int
            STDAA=0,                            // Number of Standard amino acid within binding site
            MODAA=0,                            // Number of Modified amino acid within binding site
            WAT=0,                            // Number of water molecules within binding site
            ION=0,                            // Number of ions within binding site
            COF=0,                            // Number of cofactors within binding site
            UNK=0;                            // Number of unknown within binding site
    ostringstream   ossCOF,
            ossION;
    VolSiteResult* volligand= (VolSiteResult*)NULL;
    VolSiteResult*  cavALL= (VolSiteResult*)NULL;
    ////////////////////////////////////////////////////////////////////////////
    ////////////////////////////////////////////////////////////////////////////
    ////////////////////////////// SCANNING EACH LIGAND ////////////////////////
    ////////////////////////////////////////////////////////////////////////////
    ////////////////////////////////////////////////////////////////////////////
    for (ItMole itL = List_Poten_Lig.begin(); itL != List_Poten_Lig.end(); itL++)
    {
        try
        {

            // STEP 1 - Defining the ligand
            //1.1 - Getting ligand reference:
            Molecule &ligand =**itL;
            // cout << "LOOK AT : "<<ligand.getResidu(0).getIdentifier()<<endl;
            const bool isPeptide=(ligand.numResidus() >1)?true:false;
            //1.2 - Is the ligand a cofactor
            if (ligand.getMoleType() == MoleType::COFACTOR) isCof=true; else isCof=false;

            //1.3 - Ligand ID

            ligOutput.str("");
            ligand.setUse(true);
            volligand= (VolSiteResult*)NULL;
            cavALL= (VolSiteResult*)NULL;
            NCavAll=0;
            bestICav=100000;
            bestCavRecov=0;
            bestLigRecov=0;


            //1.4 - Getting ligand geometrical center
            const Coords LigPos = ligand.getFixpos();

            //1.5 IF COFACTOR : Checking that no ligand is within the same site - Otherwise skipping it
            if (isCof)
            {
                //cout << "  ||--> COFACTOR "<<endl;
                bool check=true;
                for (ItMole itL2 = List_Poten_Lig.begin(); itL2 != List_Poten_Lig.end(); itL2++)
                {
                    const Molecule &molecule2=**itL2;
                    if (&ligand== &molecule2)continue;
                    // if (molecule2.getMoleType() == MoleType::LIGAND && calcMoleSmallDist(ligand,molecule2, 6.5)<= 6.5 ) {check=false;break;}
                    if (molecule2.getMoleType() == MoleType::LIGAND && calcSmallDist(complex,ligand,molecule2, 6.5)) {check=false;break;}
                }
                if (!check)
                {
                    //  cout << "   ||--> Ligand within the same site => stop process "<<endl;
                    NSITE--;
                    continue;
                }
            }






            // STEP 2 - CREATING THE PROTEIN :

            PercPres.clear();


            for (size_t iCh=0;iCh<nChain;++iCh)
                chainsallowed.at(iCh)=false;

            // All molecules can potentially be in protein.mol2:
            for (size_t iMole=0; iMole < nMole;++iMole)
            {
                Molecule &mole = complex.getMoleAtPos(iMole);
                if (mole.getMoleType()!=MoleType::PROTEIN
                        &&mole.getMoleType()!=MoleType::COFACTOR)continue;
                // So we consider them as usable:
                mole.setUse(true);
                MoleAllowed=false;
                for (size_t iChain=0; iChain < mole.numChains(); ++iChain)
                {
                    ResAllowed=false;
                    Chain& chain= mole.getChain(iChain);

                    const size_t nRes = chain.getCountRes();
                    for (size_t iRes = 0; iRes < nRes;++iRes)
                    {
                        Residu &residu = chain.getResidu(iRes);
                        if (residu.getAtom(0).fixpos.calcDist(ligand.getAtom(0).fixpos) > 50)
                        {
                            continue;
                        }
                        const double dist =calcMoleSmallDist(ligand,residu,6.5);
                        if (dist < 6.5){ ResAllowed=true;    break;}
                    }
                    if (!ResAllowed) { continue;}
                    chainsallowed.at(getPos(chainnames,chain.getName()))=true;
                }


            }
            if (isPeptide)
            {
                for (size_t iCh=0; iCh < ligand.numChains();++iCh)
                {
                    const std::string &n=ligand.getChain(iCh).getName();

                    chainsallowed.at(getPos(chainnames,n))=false;
                }
            }
            for (size_t iCh=0;iCh<nChain;++iCh)
            {
                if (chainsallowed.at(iCh)) PercPres.insert(pair<string,double>(chainnames.at(iCh),0));
            }


            /*                 for (size_t iCh=0;iCh<nChain;++iCh)
                 {
                     cout << chainnames.at(iCh)<<"\t"<< chainsallowed.at(iCh)<<endl;
                 }*/
            MoleList keptedwater;
            for (size_t iMole=0; iMole < nMole;++iMole)
            {
                Molecule &mole = complex.getMoleAtPos(iMole);
                mole.clearSets();
                for (size_t iChain=0; iChain < mole.numChains(); ++iChain)
                {
                    Chain& chain= mole.getChain(iChain);
                    if (!chainsallowed.at(getPos(chainnames,chain.getName())))
                        chain.setUse(false);
                }
                if (mole.getMoleType()==MoleType::WATER)
                {
                    //cout << mole.getResidu(0).getIdentifier()<< " " << calcMoleSmallDist(ligand,mole,6.5)<< " " <<mole.getChain(0).getName()<< " " << chainsallowed.at(getPos(chainnames,mole.getChain(0).getName()))<< " ";
                    const double dist=calcMoleSmallDist(ligand,mole,6.5);
                    mole.setUse(false);
                    /* if (dist >=6.5)
                    {mole.setUse(false);}
                    else*/
                    if (!mole.getChain(0).isUsed() && dist <6.5)
                    {
                        AtomSet HYDESet;
                        HYDESet.name="HYDE_BINDING_SITE";
                        HYDESet.subtype="<user>";
                        HYDESet.type="STATIC";
                        HYDESet.list.clear();
                        for (ItCAtom itA = mole.firstAtom();itA != mole.lastAtom();++itA)
                        {
                            Atom& atm=**itA;
                            if (atm.isOxygen()) HYDESet.list.push_back(&atm);
                        }
                        mole.addAtomSet(HYDESet);
                        keptedwater.push_back(&mole);
                    }
                    //mole.setUse(true);

                }
                else if (mole.getMoleType()==MoleType::PROTEIN)
                {
                    const size_t nRes = mole.numResidus();
                    for (size_t iRes=0;iRes < nRes;++iRes)
                    {
                        Residu& residu = mole.getResidu(iRes);
                        const double dist=calcMoleSmallDist(ligand,residu,6.5);
                        if (residu.getAtom(0).fixpos.calcDist(ligand.getAtom(0).fixpos) > 50)
                        {
                            residu.setUse(false);
                        }
                        else if (residu.getResType()==ResType::METAL &&
                                 dist >=6.5)residu.setUse(false);
                    }
                }
                else if (mole.getMoleType() == MoleType::COFACTOR)
                {
                    const double dist=calcMoleSmallDist(ligand,mole,6.5);
                    if (dist >=6.5)
                    {mole.setUse(false);}
                    else if (!mole.getChain(0).isUsed() && dist <6.5) mole.setUse(true);

                }
                else if (mole.getMoleType() == MoleType::LIGAND)
                {
                    mole.setUse(false);
                }
            }

            //


            for (size_t iMole=0; iMole < nMole;++iMole)
            {
                Molecule &mole = complex.getMoleAtPos(iMole);

                AtomSet HYDESet;
                HYDESet.name="HYDE_BINDING_SITE";
                HYDESet.subtype="<user>";
                HYDESet.type="STATIC";
                HYDESet.list.clear();
                const size_t nRes = mole.numResidus();
                for (size_t iRes=0;iRes < nRes;++iRes)
                {
                    Residu& residu = mole.getResidu(iRes);
                    if (!residu.isUsed())continue;
                    const bool isSite=(calcMoleSmallDist(ligand,residu,6.5)>=6.5)?false:true;
                    for (size_t iAtm=0; iAtm < residu.numAtom();++iAtm)
                    {
                        Atom& atm=residu.getAtom(iAtm);
                        if (atm.isCarbon())
                        {
                            if (&mole==&ligand)
                            {
                                atm.setColor(255,127,0);
                                mole.addAtomColor(&atm);
                            }
                            else if (isSite)
                            {

                                atm.setColor(0,255,0);
                            }
                            else atm.setColor(255,0,255);
                            mole.addAtomColor(&atm);
                        }
                        if (isSite && !atm.isHydrogen() && &mole != &ligand)HYDESet.list.push_back(&atm);
                    }

                }
                if (HYDESet.list.empty())continue;
                mole.addAtomSet(HYDESet);
            }

            //protein.addAtomSet(HYDESet);
            unsigned short nFailedResLig=0,
                    nFailedAtmLig=0,
                    nFailedResSit=0,
                    nFailedAtmSit=0;


            NSITE++;
            ostringstream osLigName;
            osLigName.str("");
            if (!verbose.empty()) osLigName<< verbose.substr(0,4)<<"_";
            osLigName<<NSITE;
            double MWeight=0, NHeavy=0;
            for (size_t i=0;i< ligand.numResidus();++i)
            {
                Residu& residu=ligand.getResidu(i);
                if (find(failedRes.begin(),failedRes.end(),&residu) != failedRes.end())
                {
                    nFailedResLig++;
                }
                const std::string& name=residu.getName();
                osLigName<< "_"<<name;

                MWeight+=residu.getWeight();
                for (size_t iAtm=0;iAtm < residu.numAtom();++iAtm)
                {
                    Atom &atom=residu.getAtom(iAtm);
                    if (atom.isHydrogen())continue;
                    if (find(failedAtm.begin(),failedAtm.end(),&atom) != failedAtm.end() || atom.getMOL2Type()=="Du")
                    {
                        nFailedAtmLig++;
                    }
                    NHeavy++;
                }
            }

            ligand.setName(osLigName.str());
            ///// STEP - GENERATING CAVITIES :
            ligand.setUse(true);
            //Molecule::Rules[MoleType::WATER]=0;

            try{
                if (isCof) ligand.setMoleType(MoleType::LIGAND);
                VolSite volsite(complex,ligand);
#ifdef ICHEM_DEBUG
                writeBoxesMOL2(osLigName.str()+"_INI",volsite.grid.getAllBox(),false,true);
#endif
                const double proj=55;
                volsite.proj(proj-20);
#ifdef ICHEM_DEBUG
                writeBoxesMOL2(osLigName.str()+"_PROJ",volsite.grid.getAllBox(),false,true);
#endif
                volsite.treatments();
#ifdef ICHEM_DEBUG
                writeBoxesMOL2(osLigName.str()+"_TREAT",volsite.grid.getAllBox(),false,true);
#endif
                volsite.clusterCAV(proj);
#ifdef ICHEM_DEBUG
                double dist;

                volsite.output_cavs_lig(ligand,osLigName.str()+"CAVSELS",true,dist,false,1);
#endif

                if (volsite.getNumCav()==0) continue;
                volligand = new VolSiteResult[5];

                volsite.structCavLig(volligand,ligand,ligand.getName(),true);
                ligand.setUse(false);
                bool nocav=false;
                for (size_t i=0;i<5;++i)
                {
                    if (volligand[i].nbcube<10)nocav=true;
                }
                if (volligand[4].nbcube>30 && nocav)nocav=false;
                if (nocav)
                {
                    delete[]volligand;
                    volligand=(VolSiteResult*)NULL;
                    cout << "no cav found"<<endl;
                    if (isCof) ligand.setMoleType(MoleType::COFACTOR);
                    continue;
                }
                VolSite volFull(complex,1.5);
#ifdef ICHEM_DEBUG
                writeBoxesMOL2(osLigName.str()+"_FINI",volsite.grid.getAllBox(),false,true);
#endif
                volFull.proj(proj-20);
#ifdef ICHEM_DEBUG
                writeBoxesMOL2(osLigName.str()+"_FPROJ",volsite.grid.getAllBox(),false,true);
#endif
                volFull.treatments();
#ifdef ICHEM_DEBUG
                writeBoxesMOL2(osLigName.str()+"_FTREAT",volsite.grid.getAllBox(),false,true);
#endif
                volFull.clusterCAV(proj);
                NCavAll=volFull.getNumCav();
                cavALL=new VolSiteResult[NCavAll];
                volFull.structCavAll(cavALL,ligand.getName()+"_CAVALL.mol2",true);


            }catch (MoleExcept &e)
            {
                cerr << e.getCode()<<endl<<e.getData()<<e.getSource()<<e.getTrace()<<endl;
                if (volligand != (VolSiteResult*)NULL)
                {
                    delete[]volligand;
                    volligand=(VolSiteResult*)NULL;
                }
                if (cavALL != (VolSiteResult*)NULL)
                {
                    delete[]cavALL;
                    cavALL = (VolSiteResult*)NULL;
                }
                if (isCof) ligand.setMoleType(MoleType::COFACTOR);
                continue;
            }

            ////// STEP - Seeking if cavity is druggable or not :
            ///

            // Seeking FULL cavity closest to ligand :
            double currLigRecov=0;


            bool found;

            for (size_t iCav=0; iCav < NCavAll;++iCav)
            {
                const Molecule& cavity= cavALL[iCav].moleRes;
                currLigRecov=0;
                for (size_t iLig=0;iLig < ligand.numAtom();++iLig)
                {
                    Atom& ligAtm=const_cast<Atom&>(ligand.getAtom(iLig));
                    if (ligAtm.isHydrogen())continue;
                    for (size_t iCav=0;iCav < cavity.numAtom();++iCav)
                    {
                        const Atom& cavAtm=cavity.getAtom(iCav);
                        found=false;
                        if (ligAtm.fixpos.calcDist(cavAtm.fixpos) > ligAtm.getVdWRadius())continue;
                        found=true;break;

                    }
                    if (!found)continue;
                    currLigRecov++;
                }

                if (currLigRecov < bestLigRecov) continue;
                bestLigRecov=currLigRecov;
                bestICav=iCav;


                for (size_t iCav=0;iCav < cavity.numAtom();++iCav)
                {
                    const Atom& cavAtm=cavity.getAtom(iCav);
                    found=false;
                    for (size_t iLig=0;iLig < ligand.numAtom();++iLig)
                    {
                        Atom& ligAtm=const_cast<Atom&>(ligand.getAtom(iLig));
                        if (ligAtm.isHydrogen())continue;
                        if (ligAtm.fixpos.calcDist(cavAtm.fixpos) > ligAtm.getVdWRadius())continue;
                        found=true;

                    }
                    if (!found)continue;
                    bestCavRecov++;
                }


            }



            if (bestICav==100000)
            {
                NSITE--;
                if (volligand != (VolSiteResult*)NULL)
                {
                    delete[]volligand;
                    volligand=(VolSiteResult*)NULL;
                }
                if (cavALL != (VolSiteResult*)NULL)
                {
                    delete[]cavALL;
                    cavALL = (VolSiteResult*)NULL;
                }
                if (isCof) ligand.setMoleType(MoleType::COFACTOR);
                continue;
            }
            VolSiteResult& volResALL=cavALL[bestICav];




            if (!wUnDrugg && volResALL.drugg < 0)
            {
                NSITE--;
                if (volligand != (VolSiteResult*)NULL)
                {
                    delete[]volligand;
                    volligand=(VolSiteResult*)NULL;
                }
                if (cavALL != (VolSiteResult*)NULL)
                {
                    delete[]cavALL;
                    cavALL = (VolSiteResult*)NULL;
                }
                if (isCof) ligand.setMoleType(MoleType::COFACTOR);
                continue;
            }


            for (ItMole it = keptedwater.begin();it != keptedwater.end();++it)
                (*it)->setUse(true);

            MoleWriter mw;
            mw.setOnlyUsed(true);
            ligand.setUse(true);

            mw.newFile(PDB_DIR+"/"+ligand.getName()+".mol2");
            ligand.renumAtom();
            ligand.renumBond();
            ligand.renumResidu();
            mw.writeMOL2(&ligand);
            ligand.clearSets();
            ligand.setUse(false);
            protein.renumAtom();
            protein.renumBond();
            protein.renumResidu();

            mw.newFile(PDB_DIR+"/"+ligand.getName()+"_PROT.mol2");
            mw.writeMOL2(complex,ligand.getName()+"_PROT");


            STDAA=0;MODAA=0;WAT=0;ION=0;COF=0;UNK=0;ossCOF.str("");ossION.str("");
            double BFactor=0;
            double NA=0;
            size_t NSiteSubStruct=0;
            for (size_t iMole=0; iMole < nMole;++iMole)
            {
                Molecule &mole = complex.getMoleAtPos(iMole);
                const size_t nRes = mole.numResidus();
                for (size_t iRes=0;iRes < nRes;++iRes)
                {
                    Residu& residu = mole.getResidu(iRes);
                    if (!residu.isUsed())continue;
                    if (calcMoleSmallDist(ligand,residu,6.5)>=6.5)
                    {
                        residu.setUse(false);
                        continue;
                    }
                    if (find(failedRes.begin(),failedRes.end(),&residu) != failedRes.end())
                    {
                        nFailedResSit++;
                    }
                    if (residu.getResType()!=ResType::WATER)
                    {
                        PercPres.at(residu.getChainName())++; // And we calculate presence percentages
                    }
                    NSiteSubStruct++;
                    switch (residu.getResType())
                    {
                    case ResType::STD_AA:   STDAA++;break;
                    case ResType::MOD_AA:   MODAA++;break;
                    case ResType::COFACTOR: COF++;ossCOF<<residu.getName()<<" ";break;
                    case ResType::METAL:    ION++;ossION<<residu.getName()<<" ";break;
                    case ResType::WATER:    WAT++;break;
                    default: UNK++;
                    }
                    for (size_t iAtm=0;iAtm < residu.numAtom();++iAtm)
                    {
                        const Atom&atom = residu.getAtom(iAtm);
                        if (find(failedAtm.begin(),failedAtm.end(),&atom) != failedAtm.end() || atom.getMOL2Type()=="Du")
                        {
                            nFailedAtmSit++;
                        }
                        if (atom.isHydrogen())continue;

                        NA++;
                        BFactor +=atom.getBFactor();
                    }


                }

            }

            if (NA > 0)
            BFactor/=NA;
            else BFactor=0;


            protein.renumAtom();
            protein.renumBond();
            protein.renumResidu();
            mw.newFile(PDB_DIR+"/"+ligand.getName()+"_SITE.mol2");
            mw.writeMOL2(complex,ligand.getName()+"_SITE");


            Molecule& cavity= cavALL[bestICav].moleRes;
            cavity.setName(ligand.getName()+"_FULL");
            mw.newFile(PDB_DIR+"/"+ligand.getName()+"_FULL.mol2");
            mw.writeMOL2(&cavity);


            Grid gridBSA;
            gridBSA.createComplexBoxes(complex,ligand,0.5,Coords(20,20,20));
            double BSA,volLig;
            gridBSA.calcBSA(complex,ligand,BSA,volLig);

            cout << verbose<<"SITE\t\n"
                 << verbose<<"HEADER\tBSA\tBFactor\tMW\tNATM\tHETNAME\n"
                 << verbose<<"VALUES\t"<<BSA<<"\t"<<BFactor<<"\t"<<MWeight<<"\t"<<NHeavy<<"\t"<<ligand.getName()<<"\n"
                 << verbose<<"HEADER\tNRES\tSTDAA\tMODAA\tNWAT\tION\tCOF\tCOFList\tIONList\tCHAINS\n"
                 << verbose<<"VALUES\t"<<NSiteSubStruct<<"\t"<<STDAA<<"\t"<<MODAA<<"\t"<< WAT <<"\t"<< ION<<"\t"<<COF<<"\t"<<ossCOF.str() <<"\t"<< ossION.str() <<"\t";
            for (size_t iCh=0;iCh<nChain;++iCh) if (chainsallowed.at(iCh)) cout << chainnames.at(iCh)<<" ";
            cout <<"\n";
            cout << verbose<<"ERRORS\tRESLIG\tRESSIT\tATMLIG\tATMSIT\n"
                 << verbose<<"VALUES\t"<< nFailedResLig<<"\t"<<nFailedResSit<<"\t"<<nFailedAtmLig<<"\t"<<nFailedAtmSit<<"\n"
                 << verbose<<"HEADER\tX\tY\tZ\n"
                 << verbose<<"VALUES\t"<<LigPos.x <<"\t"<< LigPos.y     <<"\t" << LigPos.z     <<"\n"
                 << verbose<<"HEADER\tPERC_PRES\t"<<PercPres.size()<<"\n";

            for (map<string,double>::iterator it = PercPres.begin() ; it != PercPres.end(); it++)
            {
                cout <<verbose<<"VALUES\t"<< (*it).first<< "\t"<<
                       (double)((*it).second/(double)(NSiteSubStruct-WAT))<<"\n";
            }

            cout << verbose << "CAVITY\tSize\tNPts\tVolume\tCA\tCZ\tO\tOG\tOD1\tN\tNZ\tDU\tDrugg\tLigRecov\tCavRecov"<<endl;
            cout << verbose<<"VALUES\t"
                 <<"FULL\t"
                <<volResALL.nbcube<<"\t"
               <<volResALL.volume<<"\t"
              <<volResALL.CA<<"\t"
             <<volResALL.CZ<<"\t"
            <<volResALL.O<<"\t"
            <<volResALL.OG<<"\t"
            <<volResALL.OD1<<"\t"
            <<volResALL.N<<"\t"
            <<volResALL.NZ<<"\t"
            <<volResALL.DU<<"\t"
            <<volResALL.drugg<<"\t"
            <<(bestLigRecov/NHeavy*100)<<"\t"
            <<((bestCavRecov/(double)volResALL.nbcube)*100)<<endl;
            for (size_t i=0;i<5;++i)
            {
                VolSiteResult& volRes =volligand[i];
                cout << verbose<<"VALUES\t";
                mw.newFile(PDB_DIR+"/"+volRes.moleRes.getName()+".mol2");
                mw.writeMOL2(&volRes.moleRes);
                switch (volRes.moleRes.getMoleType())
                {

                case MoleType::CAV_4:cout << "4";break;
                case MoleType::CAV_6:cout << "6";break;
                case MoleType::CAV_8:cout << "8";break;
                case MoleType::CAV_12:cout << "12";break;
                case MoleType::CAV_ALL:cout << "ALL";break;

                }
                cout <<"\t"<<volRes.nbcube<<"\t"
                    << volRes.volume<<"\t"
                    <<volRes.CA<<"\t"
                   <<volRes.CZ<<"\t"
                  <<volRes.O<<"\t"
                 <<volRes.OG<<"\t"
                <<volRes.OD1<<"\t"
                <<volRes.N<<"\t"
                <<volRes.NZ<<"\t"
                <<volRes.DU<<"\t"
                <<volRes.drugg<<"\t"
                <<((volRes.ligRecov/NHeavy)*100)<<"\t"
                <<((volRes.cavRecov/(double)volRes.nbcube)*100)<<endl;
            }
            cout << verbose<<"ENDSITE\t\n";


            if (volligand != (VolSiteResult*)NULL)
            {
                delete[]volligand;
                volligand=(VolSiteResult*)NULL;
            }
            if (cavALL != (VolSiteResult*)NULL)
            {
                delete[]cavALL;
                cavALL = (VolSiteResult*)NULL;
            }
            if (isCof) ligand.setMoleType(MoleType::COFACTOR);


        }
        catch (MoleExcept &e)
        {
            cout << e.getData()<<endl;

        }

    }
    if (wVerbose) cout << verbose<<"END"<<endl;


}
