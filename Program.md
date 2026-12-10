# Support pour les discussions, tout peut être modifié


## Dates
- mi octobre : ouverture inscription ?
- fin novembre : liste des inscrits

| NOM | Prénom | mail | position | labo | Ville |
|---|---|---|---|---|---|
| VERGAS | Ximena | ximena.vargas@im2np.fr | PhD | ISM2 | Marseille |
| LOW | Jensie | jensie.low@univ-grenoble-alpes.fr | PhD | Rolf et ANne | Grenoble |
| TEMEY | Maewenn | maewenn.temey@ens-lyon.fr | PhD | LCH | Lyon |
| GRINCOURT | Remi | remi.grincourt@ens-lyon.fr | PhD | ISA | Lyon |
| LAPLANCHE | Ysée | ysee.laplanche@ens-lyon.fr | M2 | ENSL | Lyon |
| OLLIER | Theo | theo.ollier@ens-lyon.fr | M2 | ENSL | Lyon |
| MOUTTE--MILLOT | Marin | marin.moutte--millot@ens-lyon.fr | M2 | ENSL | Lyon |
| CAPUTO | Dimtri | dimitri.caputo@univ-grenoble-alpes.fr | Post-doc | - | Grenoble |
| SMATI | Sabrina | sabrinasmati.ss@gmail.com | ?? | ?? | ?? |
| BURGARD | Victor | victor.burgard@ens-lyon.fr | M2 | ENSL | Lyon |
| TAHIR | Zeeshan | zeeshan.tahir@etu.univ-lyon1.fr | M2 | UCBL | Villeurbanne |
| HAFIZ | Shams | hafiz-luqman.shams@etu.univ-lyon1.fr | M2 | UCBL | Villeurbanne |
| ONUOHA | Ojikeme | ejikeme.onuoha@etu.univ-lyon1.fr | M2 | UCBL | Villeurbanne |

- 18-22 january 2027 : course

## TODO
- [ ] parler avec Emmanuel des aspects pratiques
- [ ] demander aux participants leurs attentes, leurs aquis cote linux/python/MD
- [ ] prochaine reunion 18/12 9h30

## Day 1 (Mo 18/02/27): introduction to MD [Florian/Natacha]

### Morning: Lecture:
- Principles of molecular dynamics (MD); concepts of force fields and the water model; brief overview of parameterization strategies; integrators, thermostats and barostats; key concepts in statistical mechanics (partition function, Boltzmann distribution, free energy)
- Overview of a few examples? (to illustrate the types of questions that can be addressed using MD)
- Introduction to adenylate kinase: the concept of catalysis, the importance of a reaction’s environment, the structure-property relationship, general properties of proteins, the importance of conformational changes and fluctuations, the need for dynamics and statistics.
- AI-generated datasets (Otten et al.)
- MD in practice: terminology and overview of file types, overview of the workflow: system preparation → minimization → heating/equilibration → simulation


### Afternoon : practicals

- box preparation and minimization/heating/equilibration; 
- before leaving, start the overnight runGROMACS (with tutorials);
-  VMD; 
- show how a topology file is organized and how it can be modified if necessary;
-  inspect the force field files
-
### Claire's remarks
-  Pour le jour 1, je proposerai de faire la préparation du fichiers de position initial à partir des fichiers de la PDB, pour que les personnes aient toutes les étapes et aussi se posent les questions associées :  
1. un fichier PDB représente des informations d’un système très spécifique dans des conditions spéciales, lequel dois-je choisir  et quelles sont les hypothèses associées ?  
1. un fichier PDB contient des informations partielles (hydrogène, état de protonation), et des informations “jetées” (position des molécules d’eau, ligand  ou ions parfois, plusieurs positions parfois, residus manquants, mutations,...).
1. comment je complète ces informations ?  

## Day 2 (Tu 19/01/27): Trajectory Analysis [Who?]

### Morning: Lecture
Continuation of Day 1’s lecture? Or an introduction to machine learning/AI for trajectory analysis? Something else?


###  Afternoon: Practical 
Trajectory analysis in Python (Jupyter notebooks; MDAnalysis/mdtraj sklearn for ML?)
- Am I interested in the overall 3D displacement and rotation of my protein? Alignment
- Is my simulation stable? Do the Mg²⁺ ion or the ligand remain in the same place? RMSD
- Which parts of the protein are moving? RMSF
- Do I see parts that are folding/unfolding?
Ramachandran angles, secondary structure
- Do I have interactions such as pi-stacking, salt bridges, or Leonard-Jones bonds? Distances, measurement tools, and methods for describing interaction networks?
- Are my distances comparable to experimental data? FRET distances
- Analysis of a mean, standard deviation, autocorrelation time, and calculation of an error bar
- Do I observe global trends? Analysis of variable correlations. PCA
- Do I observe sets of open/closed/intermediate conformations? Clustering
- Projection of a state density onto a chosen variable, PMF

- Addressing the issue of stochasticity/reproducibility in simulations; “numerical experiments”;
- How can simulations be validated? Replicates, comparisons, and comparisons with experimental data
- FRET data [to be found]: calculation of corresponding distances and comparison


## Day 3 (We 20/01/27): Enhanced sampling and free energy profiles along collective variables [Florian]
### Morning lecture:
- Statistical mechanics: definition of free energy, the free energy profile along a collective variable; relationship between barrier height, rate, and Kramers’ theory;
- Umbrella sampling: setup, PMF reconstruction with MBAR
- Adaptive methods: theoretical foundations of weight-metadynamics and/or ABF
- String method in collective variables?

## Day 4 (Th 21/01/27): Markov State Models  [Claire]
(définitions, clustering / clustering cinétique, principes variationnels; implied timescales? Chapman-Kolmogorov test? TICA; VAMPnets?)

### Lectures / Lab

#### Note: The analysis of Day 1 trajectories may include concepts that we will later use in general or in MSM
1. the concept of clustering (distances in a high-dimensional space)
2. measures of descriptors: distances/angles => hydrogen bonds, salt bridges
3. the concept of dimensionality reduction (consider a simple example: PCA)
4. The concept of PMF
5. Transitions between two states and their characteristics

#### Course Concepts
- Definition of an MSM
- Links to experiments (FRET or NMR experiments)
- Objective: Define an MSM whose parameters are derived from a MD simulation (number of clusters, cluster definitions, calculation of a transition matrix)
- Validation of MSMs
- Simple case with an “ideal” MD trajectory where many transitions are observed and the projection is straightforward (TP: MSM on the rotation of a methyl group)
- Challenges and solutions for conformational transitions
        ◦ Clustering: more “intelligent” dimensionality reduction (PCA → TICA, Vampnets, others)
        ◦ Two-step clustering:  structural, then kinetic.

- Advantages of the MSM:
        ◦ Solid theoretical foundations
        ◦ Available numerical tools
        ◦ Application of the model to time scales not visible in the trajectory
        ◦ Kinetic calculations, potentially over the long term, in to
- Désavantages du MSM
        ◦ difficile de vraiment valider
        ◦ difficile de mesurer des barres d’erreur
        ◦ hypothèses sur les probabilités conditionelles
        ◦ biais du choix des trajectoires

#### TP1 : MSM sur rotation d’un methyle
#### TP2 : MSM sur trajectoire Cui
#### TP2 : Simulations/Analyses d'un MSM

## Day 5 (Fr 22/01/27) : QM/MM for enzymatic reactivity [Natacha]
### matin: théorie/méthodes 
### TP: reaction mechanism and profile 










