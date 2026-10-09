#ifndef INTERACTION_H
#define INTERACTION_H


#include <memory>

#include "headers/ICMole/molecule.h"
#include "headers/ICMole/fingerprint.h"
#include "headers/ICCore/neighbor_search.h"


namespace ICMole {

  struct InteractionParameters {

    // Distances max
    double Dist_H = 3.5; // HBond maximal distance
    double Dist_Hyd = 4.5; // Hydrophobic maximal distance
    double Dist_Ionic = 4.0; // Ionic maximal distance
    double Dist_Metal = 2.8; // Metal/Acceptor maximal distance
    double Dist_Arom = 5.5; // Aromatic (pi-stacking) maximal distance
    double Dist_PiCation = 5.0; // PI-Cation maximal distance
    double Dist_WHBond = 3.5; // Weak H-Bond maximal distance
    
    // Distances min
    double dist_H = 2.3; // HBond minimal distance
    double dist_Hyd = 3.2; // Hydrophobic minimal distance
    double dist_Ionic = 2.3; // Ionic minimal distance
    double dist_Metal = 1.8; // Metal/Acceptor minimal distance
    double dist_Arom = 3.2; // Aromatic minimal distance between center
    double dist_WHBond = 2.3; // Minimal distance of weakhbond
    double dist_PiCation = 2.3; // Minimal distance of pi-cation
    
    
    // Angles
    double Angl_H = M_PI; // Median angle for HBond interactions
    double AngT_H = M_PI / 3; // +/- possible deviation for HBond angle
    double Angl_AromFF = M_PI; // Median Aromatic Face to Face angle
    double AngT_AromFF = M_PI / 6; // +/- possible deviation for Aromatic Face to Face angle
    double Angl_AromEF = M_PI / 2; // Median Aromatic Edge to Face angle
    double AngT_AromEF = M_PI / 3; // possible deviation for Aromatic Edge to Face angle
    double Angl_PiCation = M_PI; // Median angle for PI-Cation interaction
    double AngT_PiCation = M_PI / 6; // Possible deviation for PI-Cation interaction
    double Angl_WHBond = M_PI; // Median angle for Weak H-Bond interaction
    double AngT_WHBond = M_PI / 6; // Possible deviation for Weak H-Bond interaction
  };

  /**
   * @brief How redundant aromatic stackings between two fused ring systems are
   * reported (-mergeStack). Applies per (ligand fused ring system, receptor
   * residue fused ring system, interaction type) group.
   */
  enum class StackMerge {
    NONE,     /*!< Report every ring-ring stacking (-mergeStack noMerge) */
    CLOSEST,  /*!< Keep only the shortest centre-centre stacking */
    CENTER    /*!< Face/Face: one stacking between the planes fitted on all the
                   stacking rings of each system. Edge/Face: as CLOSEST.
                   Default of the IFP and ints tools */
  };

  /**
   * @brief Interaction detection settings given on the command line of the ints
   * tool, also used by grim when it detects the interactions itself (structure
   * inputs): distance thresholds (Angstrom), angles (given in degrees on the
   * command line, stored in radian like InteractionParameters), stacking merge.
   */
  struct InteractionSettings {
    InteractionParameters params;
    StackMerge stackMerge = StackMerge::CENTER;

    /**
     * @brief Read one command line option (-d_Hb ... -D_WHb, -a_H ... -at_Pic,
     * -mergeStack)
     * @return false when the option is not an interaction setting
     * @throw MoleExcept on an invalid value
     */
    bool parseOption(const std::string& name, const std::string& value);
  };

  struct resbest {
    Atom *atmP = nullptr;
    Atom *atmL = nullptr;
    double dist = std::numeric_limits<double>::max();
    unsigned short id = 0;
  };


  struct InterPoint {
      int point;
      ICMole::Atom* Prot_Ref;
      ICMole::Atom* Lig_Ref;
      Coords center; // center of the two points
      unsigned int interaction;
      double dist;
      double angle;
      int merged_to;

      // Set on a stacking merged over several rings (-mergeStack center):
      // Prot_Ref / Lig_Ref stay the ring centres of the closest ring pair (for
      // residue lookup), while the interaction points are the fitted centroids.
      bool stackMerged = false;
      Coords protCentroid;      // protein ring-system centroid
      Coords ligCentroid;       // ligand ring-system centroid
      AtomList mergedLigAtoms;  // ligand atoms of all merged rings
      AtomList mergedProtAtoms; // protein atoms of all merged rings

      InterPoint(const InterPoint  &p):
        point(p.point),
        Prot_Ref(p.Prot_Ref),
        Lig_Ref(p.Lig_Ref),
        center(p.center),
        interaction(p.interaction),
        dist(p.dist),
        angle(p.angle),
        merged_to(p.merged_to),
        stackMerged(p.stackMerged),
        protCentroid(p.protCentroid),
        ligCentroid(p.ligCentroid),
        mergedLigAtoms(p.mergedLigAtoms),
        mergedProtAtoms(p.mergedProtAtoms) {}

      // Protein / ligand side interaction points
      const Coords& protPoint() const;
      const Coords& ligPoint()  const;


      InterPoint(const int& p, Atom* const protein, Atom* const ligand, const Coords& center, const unsigned int& int_type, const double& dist, const double& angl= -100000) :
        point(p),
        Prot_Ref(protein != nullptr ? protein : nullptr),
        Lig_Ref(ligand != nullptr ? ligand : nullptr),   
        center(center),
        interaction(int_type),
        dist(dist),
        angle(angl),                
        merged_to(-1) {}   

  };


  struct InterResults {
    Molecule Ints;
    unsigned short CA, CZ, O, N, NZ, OD1, Zn;
    std::vector<InterPoint> listInters;
    std::string IFPString;
    Fingerprint IFP;
    std::string chainA;
    std::string chainB;

    InterResults():CA(0),CZ(0),O(0),N(0),NZ(0),OD1(0),Zn(0),chainA(""),chainB(""){}
  };


  class Interactions {

    Complex& complex;

    InteractionParameters params;


      /**
      * @brief Filtering rules to detect only some interactions
      * Set to true when the interaction needed to be detected
      */
      bool wInterType[NB_INTTYPE];


    /**
     * @brief Merge
     * hydrophobic interactions
     * @param interResult : interaction set to be merged
     */
    void mergeInteractions(InterResults& interResult)const;

    /**
     * @brief Redundant aromatic stacking handling, see StackMerge. The IFP and
     * ints tools set CENTER by default; other users keep every stacking.
     */
    StackMerge stackMerge = StackMerge::NONE;

    /**
     * @brief Merge the aromatic stackings formed between one ligand fused ring
     * system and one receptor residue fused ring system (per interaction type),
     * according to stackMerge. Merged interactions are hidden (merged_to).
     * @param ligand : ligand molecule the interactions were detected on
     * @param interResult : interaction set to be merged
     */
    void mergeStackings(Molecule& ligand, InterResults& interResult) const;

    /**
     * @brief Receptor atoms searched around the ligand atoms (protein heavy
     * atoms, then aromatic ring centres) and their KD-tree
     */
    struct ReceptorSearch {
        ICCore::NeighborSearch     search;
        std::vector<Atom*> atoms;
    };

    /**
     * @brief Canonical interaction order: detection pairs sorted by (ligand
     * atom, receptor point) instead of KD-tree traversal order (see
     * setCanonicalOrder)
     */
    bool canonicalOrder = false;

    /** @brief Set by prepareReceptor(), shared by copies of this object */
    std::shared_ptr<const ReceptorSearch> preparedReceptor;

    std::shared_ptr<ReceptorSearch> buildReceptorSearch() const;


  public:
      /**
      * @brief Constructor
      * @param complex with a least one molecule set a protein
      */
      Interactions(ICMole::Complex &complex);

      /**
      * @brief Build the receptor KD-tree once for all following
      * detectInteractions() calls, instead of once per call. Must be called
      * again after moving receptor atoms.
      */
      void prepareReceptor();

      /** @brief Back to one receptor KD-tree per detectInteractions() call */
      void releaseReceptor() { preparedReceptor.reset(); }

      /**
      * @brief Report the interactions in a canonical order, independent of the
      * spatial search structure: (ligand atom, receptor point) pairs, receptor
      * points around ligand rings, ligand rings then receptor rings. Same
      * interactions and fingerprints as the default order; the ints triplet
      * fingerprints and grim depend on the order and keep the default one.
      */
      void setCanonicalOrder(bool canonical) { canonicalOrder = canonical; }


      /**
      * @brief Determine interaction molecule buriedness
      */
      void calcenfouiss(std::string mol_name);

      
      /**
      * @brief Adds a detected interaction to the interaction result container
      *
      * Creates a new interaction entry between ligand and protein atoms, storing the
      * interaction type, distance, and angle if there is. The interaction center is
      * defined as the midpoint between the two atom coordinates. Also updates the
      * corresponding interaction counters based on interaction type.
      *
      * @param interResult Interaction result structure where the new interaction is added
      * @param atomP Protein atom involved in the interaction
      * @param atomL Ligand atom involved in the interaction
      * @param dist  Distance between the two atoms
      * @param NInter Incremental interaction index counter
      * @param angle Optional pointer to the angle value; if null, angle is set to -100000]
      * @param interactionType Type of interaction (e.g. hydrogen bond, metal, ionic, etc)
      */
      void addInteraction(InterResults& interResult, Atom& atomP, Atom& atomL, double dist, int& NInter, double* angle, unsigned int interactionType) const;
      
      /**
      * @brief Processes and filters hydrophobic interactions between ligand and protein atoms
      *
      * Identifies hydrophobic contacts between nonpolar ligand and protein atoms
      * Applies distance constraints and optionally evaluates the local hydrophobic
      * environment using a KD-tree search to ensure a sufficiently hydrophobic
      * protein neighborhood
      *
      * @param atomL Ligand atom being is nonpolar
      * @param atomP Protein atom being tested nonpolar
      * @param dist  Distance between ligand and protein atoms.
      * @param oldh  If false, local hydrophobic density is evaluated around the protein atom
      * @param interResult Interaction result container where detected interactions are stored
      * @param hydlist Map of residues to their best hydrophobic contact, used to merge close contacts
      * @param neighborSearch KD-tree object used for spatial neighborhood queries
      * @param proteinAtoms List of protein atoms used in neighbor search results
      */
      void processHydrophobicInteraction(Atom& atomL, Atom& atomP, double dist, bool oldh, InterResults& interResult, std::map<Residu*, ICMole::resbest>& hydlist, const ICCore::NeighborSearch& neighborSearch, const std::vector<Atom*>& proteinAtoms) const;        
      
      /**
      * @brief Detects hydrophobic interactions between aromatic rings of ligand and protein
      *
      * Compares all aromatic cycles in the ligand and protein, checking for hydrophobic
      * contacts between their atoms within the allowed distance range
      * Each valid atom pair between two aromatic rings is recorded as a hydrophobic interaction
      *
      * @param ligand Ligand molecule containing potential aromatic rings
      * @param receptors Receptor molecules containing potential aromatic rings, in load order
      * @param interResult Container where detected interactions are stored
      * @param NInter Incremental interaction index counter
      * @param dist_H Minimum allowed hydrophobic distance
      * @param Dist_H Maximum allowed hydrophobic distance
      */
      void checkAromaticHydrophobicInteractions(Molecule& ligand, const std::vector<Molecule*>& receptors, InterResults& interResult, int& NInter, double dist_H, double Dist_H) const;
    
      /**
      * @brief Detects aromatic-aromatic and pi-cation interactions between ligand and protein rings ( I already have the function, this part must be deleted)
      *
      * Uses a KD-tree spatial neighbor search around ligand aromatic ring centers
      * to identify nearby protein aromatic rings or cationic atoms. Depending on
      * geometry and orientation, records either face-to-face, edge-to-face, or pi-cation
      * interactions.
      *
      * @param ligand Ligand molecule containing aromatic rings
      * @param neighborSearch KD-tree used to query protein atoms near ligand ring centers
      * @param proteinAtoms List of protein atoms indexed by the KD-tree
      * @param max_allowed_dist Maximum allowed distance between ring centers
      * @param interResult Interaction result container where interactions are stored
      * @param wInterType Boolean array controlling which interaction types are enabled
      * @param NInter Incremental interaction index counter
      * @param min_allowed_dist Minimum allowed distance between ring centers
      */
      void processAromaticInteractions(Molecule& ligand, const ICCore::NeighborSearch& neighborSearch, const std::vector<Atom*>& proteinAtoms, double max_allowed_dist, InterResults& interResult, const bool* wInterType, int& NInter, double min_allowed_dist) const;

     
      /**
      * @brief Checks for a case of metal interaction involving nitrogen and link to sulfonamide atoms
      *
      * Detects metal interactions between ligand atoms (nitrogen, sulfonamide)
      * and metal ions in the protein (e.g Zn, Fe, Mg) and applies metal specific distance thresholds
      * and records valid interactions.
      *
      * @param atomL Ligand atom to evaluate a potential nitrogen donor
      * @param atomP Protein atom is a metal
      * @param dist  Distance between the two atoms
      * @param interResult Interaction container to store results
      * @param NInter Interaction index counter
      */
      void checkMetalNitrogenSulfonamideCase(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const;

      /**
      * @brief Detects general metal interactions between ligand and protein atoms
      *
      * This function checks whether a ligand atom is an acceptor and the protein atom is a metal and if these two are within the distance range
      * then it records a metal interaction. Also When the distance is slightly below 3.4 and the atomic types suggest possible coordination 
      * (e.g. metal acceptor, metal anion, or nitrogen near a metallic atom), we set the property metal acceptor to true
      *
      * @param atomL Ligand atom being tested as an acceptor
      * @param atomP Protein atom acts as a metal
      * @param dist  Distance between ligand and metal atom
      * @param interResult Container where the interaction will be recorded
      * @param NInter Running interaction counter
      */
      void checkMetalInteractions(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const;

      /**
      * @brief Detects hydrogen bonds where the ligand atom acts as an acceptor and the protein atom as a donor
      *
      * Applies geometric criteria (distance and angle) to identify a hydrogen bond
      *
      * @param atomL Ligand atom acting as hydrogen bond acceptor
      * @param atomP Protein atom acting as hydrogen bond donor
      * @param dist  Distance between donor and acceptor
      * @param interResult Interaction container where results are stored
      * @param NInter Incremental interaction counter
      */
      void checkHydrogenBondLigandAcceptor(Atom& atomL, Atom& atomP, double dist,  InterResults& interResult, int& NInter) const;

      /**
      * @brief Detects hydrogen bonds where the ligand atom acts as a donor and the protein atom acts as an acceptor
      *
      * Applies geometric criteria (distance and angle) to identify a hydrogen bond
      *
      * @param atomL Ligand atom being tested as hydrogen donor
      * @param atomP Protein atom being tested as acceptor
      * @param dist  Distance between the two atoms
      * @param interResult Interaction container where results are stored
      * @param NInter Incremental interaction index counter
      */
      void checkHydrogenBondLigandDonor(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const;



      /**
       * @brief Detects hydrogen bonds where the ligand atom acts as a acceptor and the protein atom acts as a weak donor
       *
       * Applies geometric criteria (distance and angle) to identify a weak hydrogen bond
       *
       * @param atomL Ligand atom being tested as hydrogen acceptor
       * @param atomP Protein atom being tested as weak donor
       * @param dist  Distance between the two atoms
       * @param interResult Interaction container where results are stored
       * @param NInter Incremental interaction index counter
       */
      void checkWeakHydrogenBondLigandAcceptor(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const;
      
      
      /**
       * @brief Detects weak hydrogen bonds where the ligand atom acts as a weak acceptor and the protein atom acts as a weak donor or a donor
       *
       * Applies geometric criteria (distance and angle) to identify a weak hydrogen bond
       *
       * @param atomL Ligand atom being tested as a weak acceptor
       * @param atomP Protein atom being tested as weak donor or a donor
       * @param dist  Distance between the two atoms
       * @param interResult Interaction container where results are stored
       * @param NInter Incremental interaction index counter
       */
      void checkWeakHydrogenBondLigandWeakAcceptor(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const;

      /**
       * @brief Detects weak hydrogen bonds where the ligand atom acts as a donor and the protein atom acts as a weak acceptor
       *
       * Applies geometric criteria (distance and angle) to identify a weak hydrogen bond
       *
       * @param atomL Ligand atom being tested as hydrogen donor
       * @param atomP Protein atom being tested as a weak acceptor
       * @param dist  Distance between the two atoms
       * @param interResult Interaction container where results are stored
       * @param NInter Incremental interaction index counter
       */
      void checkWeakHydrogenBondLigandDonorProteinWeakAcceptor(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const;
      
      /**
       * @brief Detects weak hydrogen bonds where the ligand atom acts as a weak donor and the protein atom acts as an acceptor or a weak acceptor
       *
       * Applies geometric criteria (distance and angle) to identify a weak hydrogen bond
       *
       * @param atomL Ligand atom being tested as weak hydrogen donor
       * @param atomP Protein atom being tested as weak acceptor
       * @param dist  Distance between the two atoms
       * @param interResult Interaction container where results are stored
       * @param NInter Incremental interaction index counter
       */
      void checkWeakHydrogenBondLigandWeakDonorProteinAcceptor(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const;

      
      /**
      * @brief Detects ionic interactions where the ligand atom is anion and the protein is either cation or metal 
      *
      * The geometric criteria distance must be in range to detect the intertaction
      *
      * @param atomL Ligand atom acts as an anion
      * @param atomP Protein atom acts as either cation or metal 
      * @param dist  Distance between the two atoms
      * @param interResult Interaction container where results are stored
      * @param NInter Incremental interaction index counter
      */
      void checkIonicProteinInteractions(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const;
      
      /**
      * @brief Detects ionic interactions where the ligand atom is cation and the protein is anion
      *
      * The geometric criteria distance must be in range to detect the intertaction
      *
      * @param atomL Ligand atom acts as a cation
      * @param atomP Protein atom acts as an anion 
      * @param dist  Distance between the two atoms
      * @param interResult Interaction container where results are stored
      * @param NInter Incremental interaction index counter
      */
      void checkIonicLigandInteractions(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const;


      /**
      * @brief Detects Pi-cation interactions between ligand cationic atoms and aromatic rings in the protein
      *
      * Applies geometric and distance criteria to identify pi-cation interactions,
      * where a positively charged ligand atom is positioned near the center of
      * an aromatic ring (represented by the dummy atom "DuCy" in the protein)
      * The angle between the aromatic ring and the ligand ring vector
      * must fall within the allowed tolerance range for this interaction
      *
      * @param atomL Ligand atom being tested as a cation
      * @param atomP Protein dummy atom representing the aromatic ring center
      * @param dist  Distance between the ligand atom and the ring center
      * @param interResult Interaction container where detected interactions are stored
      * @param NInter Incremental interaction index counter
      */
      void checkPiCationInteraction(Atom& atomL, Atom& atomP, double dist, InterResults& interResult, int& NInter) const;


      /**
      * @brief Detect interaction according to geometric rules
      * @param ligand : molecule to detect interaction with
      * @param interResult : Detected interactions are score here
      * @param wMerge : Merge hydrophobic interactions
      */
      void detectInteractions(Molecule& ligand, InterResults& interResult, bool wMerge = true, bool oldh = true) const;


      /**
      * @brief Convert interResults in a human readable string
      * @param interResult : interactions set
      * @return string describing the binding mode
      */
      std::string toString(const  InterResults& interResult)const;


      /**
      * @brief Convert a binding mode into a molecule
      * @param interResults : interactions set to be converted
      * @param Ligand : True when generating ligand positionned molecule
      * @param Protein : True when generating protein positionned molecule
      * @param Center : True when generating centered positionned molecule
      * @param Merge : True when generation all positions molecule
      */
      void interToMOL2(  InterResults& interResult, const bool&Ligand, const bool&Protein, const bool&Center, const bool&Merge)const;

      void mergeInteractions();
      void loadTripletsComb(const bool full);

      static double *path_dist;
      static				 unsigned int  path_dist_size;
      static				 unsigned int  size_triplets;
      static char Int_TO_Char[10];
      static int vect_list[1000][1000];
      static bool Load_triplet;
      Fingerprint& generateTriplets(InterResults &interResult, const bool full);


      /**
      * @brief Convert a binding mode into a residu-based fingerprint
      * @param interResult : interaction set to be converted
      * @param fgpType : 0-standard IFP \
      * 1-polar IFP\
      * 2-extended IFP
      * 3-extended polar IFP
      *
      */
      void genIFP(InterResults& interResult, const unsigned int& fgpType=0) const;

      /**
      * @brief Detect only the interaction types encoded by an IFP profile
      * mask (as built for --all, --basic..., see genIFP); all types are
      * detected otherwise
      */
      void detectIFPTypes(const unsigned int& activeBits);


      bool comparaisoninterface (InterResults* i,InterResults* j) {
          return (i->Ints.getMaxNumAtom() >j->Ints.getMaxNumAtom());
      }


      
      // Thresholds, angles and stacking merge in one go (ints / grim options)
      void applySettings(const InteractionSettings& settings) {
          params = settings.params;
          stackMerge = settings.stackMerge;
      }

      // Redundant stacking merging (-mergeStack)
      void setStackMerge(StackMerge mode) { stackMerge = mode; }
      StackMerge getStackMerge() const    { return stackMerge; }

      /**
       * @brief Parse a -mergeStack value ("center", "closest" or "noMerge")
       * @throw MoleExcept on any other value
       */
      static StackMerge parseStackMerge(const std::string& value);

       // Setters for maximal distances
      void setDist_H(double d)         { params.Dist_H        = d; }
      void setDist_Hyd(double d)       { params.Dist_Hyd      = d; }
      void setDist_Ionic(double d)     { params.Dist_Ionic    = d; }
      void setDist_Metal(double d)     { params.Dist_Metal    = d; }
      void setDist_Arom(double d)      { params.Dist_Arom     = d; }
      void setDist_PICation(double d)  { params.Dist_PiCation = d; }
      void setDist_WHBond(double d)    { params.Dist_WHBond   = d; } 

      // Setters for minimal distances
      void setMinDist_H(double d)        { params.dist_H        = d; }
      void setMinDist_Hyd(double d)      { params.dist_Hyd      = d; }
      void setMinDist_Ionic(double d)    { params.dist_Ionic    = d; }
      void setMinDist_Metal(double d)    { params.dist_Metal    = d; }
      void setMinDist_Arom(double d)     { params.dist_Arom     = d; }
      void setMinDist_PICation(double d) { params.dist_PiCation = d; }
      void setMinDist_WHBond(double d)   { params.dist_WHBond   = d; }



      /**
       * @brief Angle between the donor, the hydrogen and the acceptor atoms for an hydrogen bond.
       * @param angl : in radian
       *
       * Default : PI (180 degrees)
       */
      void setAngl_H(double angl) { params.Angl_H = angl; }


      /**
       * @brief Tolerance for the hydrogen bond angle.
       * @param angl : in radian
       *
       * Default : PI/3 (60 degrees) - The range by default is 180° +/- 60
       */
      void setAngl_Tol_H(double angl) { params.AngT_H = angl; }


      /**
       * @brief Angle between the two aromatic rings in a face to face interaction.
       * @param angl : in radian
       *
       * Default : PI (180 degrees)
       */
      void setAngl_AromFF(double angl) { params.Angl_AromFF = angl; }


      /**
       * @brief Tolerance for the face to face interaction angle. Default : PI/6 (30 degrees) - The range by default is 180 +/- 30
       * @param angl : in radian
       */
      void setAngl_Tol_AromFF(double angl) { params.AngT_AromFF = angl; }


      /**
       * @brief Angle between the two aromatic rings in a edge to face interaction.
       * @param angl : in radian
       *
       * Default : PI/2 (90 degrees)
       */
      void setAngl_AromEF(double angl) { params.Angl_AromEF = angl; }


      /**
       * @brief Tolerance for the edge to face interaction angle.
       * @param angl : in radian
       *
       * Default : PI/3 (60 degrees) - The range by default is 90 +/- 60
       */
      void setAngl_Tol_AromEF(double angl) { params.AngT_AromEF = angl; }


      /**
       * @brief Angle between the vector aromatic center-cation and the normal vector of the aromatic cycle.
       * @param angl : in radian
       *
       * Default : PI (180 degrees)
       */
      void setAngl_PICation(double angl) { params.Angl_PiCation = angl; }


      /**
       * @brief Tolerance for the PI Cation interaction angle.
       * @param angl : in radian
       *
       * Default : PI/6 (20 degrees) - The range by default is 180 +/- 20
       */
      void setAngl_Tol_PICation(double angl) { params.AngT_PiCation = angl; }



      /**
       * @brief Angle between the HBond acceptor, the hydrogen and the HBond donor in Weak HBond interaction.
       * @param angl : in radian
       *
       * Default : PI (180 degrees)
       */
      void setAngl_WHBond(double angl) { params.Angl_WHBond = angl; }


      /**
       * @brief Tolerance for Weak HBond interaction angle
       * @param angl : in radian
       *
       * Default : PI/6 (20 degrees) - The range by default is 180 +/- 20
       */
      void  setAngl_Tol_WHBond(double angl) { params.AngT_WHBond = angl; }


      /**
       * @brief Maximum distance allowed between the acceptor and the donor in an Hydrogen Bond.
       * @return distance in angstroems
       */
        double getDist_H() const { return  params.Dist_H; }


      /**
       * @brief Maximum distance allowed between two hydrophobic atoms.
       * @return
       */
      double getDist_Hyd() const { return  params.Dist_Hyd; }


      /**
       * @brief Maximum distance allowed between an anion and a cation.
       * @return
       */
      double getDist_Ionic() const  { return params.Dist_Ionic; }


      /**
       * @brief Maximum distance allowed between a metal and an acceptor
       * @return
       */
      double getDist_Metal() const  { return params.Dist_Metal; }


      /**
       * @brief  Maximum distance allowed between centers of two aromatic rings.
       * @return
       */
      double getDist_Arom() const  { return params.Dist_Arom; }


      /**
       * @brief Angle between the donor, the hydrogen and the acceptor atoms for an hydrogen bond.
       * @return
       */
      double getAngl_H() const { return params.Angl_H; }


      /**
       * @brief Tolerance for the hydrogen bond angle.
       * @return
       */
      double getAngl_Tol_H() const { return params.AngT_H; }


      /**
       * @brief Angle between the two aromatic rings in a face to face interaction.
       * @return
       */
      double getAngl_AromFF() const { return params.Angl_AromFF ;}


      /**
       * @brief Tolerance for the face to face interaction angle.
       * @return
       */
      double getAngl_Tol_AromFF() const { return params.AngT_AromFF; }


      /**
       * @brief Angle between the two aromatic rings in a edge to face interaction.
       * @return
       */
      double getAngl_AromEF() const { return params.Angl_AromEF; }


      /**
       * @brief Tolerance for the edge to face interaction angle.
       * @return
       */
      double getAngl_Tol_AromEF() const { return params.AngT_AromEF; }


      // inline ICMole::Grid& getGrid() { return grid; }
      inline const ICMole::Coords& getCenter(const InterResults& interresult, unsigned const int& n) const {return interresult.listInters.at(n).center;}

  };


  /////////////////////////////////// IFP LAYOUT ///////////////////////////////
  // Shared by Interactions::genIFP and the IFP ensemble mode

  /**
   * @brief Bit (0..10) of an interaction type within the bits of a residue
   * @return -1 when the type is not encoded
   */
  int ifpInteractionBit(unsigned int interaction);

  /** @brief Bits per residue of an IFP profile mask: 7 with the --old layout flag, 11 otherwise */
  short ifpBitsPerResidue(unsigned int activeBits);

  /** @brief True when an interaction bit (ifpInteractionBit) is encoded by the profile mask */
  bool ifpBitActive(unsigned int activeBits, int bit);

  /** @brief Receptor residues of the IFP of a complex, in fingerprint order */
  std::vector<Residu*> ifpResidues(const Complex& complex);

  /** @brief Residue an interaction is credited to (owner of the ring for stackings) */
  Residu* ifpResidueOf(const InterPoint& interaction);

  /** @brief Label of a residue in the IFP definition: "|" + chain + padding + residue code */
  std::string ifpResidueLabel(const Residu& residue, short bitsPerResidue);

  /** @brief Name of an interaction type as listed by the IFP tool (e.g. "HBond_PROT") */
  std::string interactionName(unsigned int interaction);
}

#endif // INTERACTION_H
