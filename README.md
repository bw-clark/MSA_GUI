CREATED BY BENNETT CLARK 
ARPIL 15TH 2025
MSAC Version 0.4

WHAT'S NEW in 0.4:
- CHANGABLE BACKGROUND COLORS
- VIEWABLE AND MULTI-QUEUEING SYSTEM
- BUG FIXES
- ANALYSIS WINDOW --> AUTOMATIC WORKUP GENERATION IN WORKUP DROPDOWN
- DIHEDRAL ANGLE DISTRIBUTION VISUALIZATION WITHIN PLOT DROPDOWN
- STATISTICS FOR CLUSTERING (SPHERICITY, INERTIA, SILHOUTTE SCORES)
- COUNTER FOR CLUSTERING ITERATION PROCESS (REPEAT CLUSTERING ALGS TO OPTIMIZE)
- PCA FOR ANGLE/DISTANCE CLUSTERING AND VISUALIZATION OF PCA1/PCA2 DISTRIBUTION
- KABSCH ALGORITHM AND IMPLEMENTATION OF COORDINATE BASED (RMSD) CLUSTERING FOR DBSCANS/K++MEANS
- AVERAGE STRUCTURE OUTPUT USING ROTATIONS WITHIN CLUSTERS

Welcome to the Python Based MSA-MD & Clustering User Interface (pyMSA&C-UI)!

The goal of this program is to simplify the MSA-MD, Clustering, and Initial HF calculation
process into a few simple button clicks--as opposed to manual command line work. The interface was
created using the pre-installed python module tkinter. Ensure that the current python version is at
least 3.1 before running (or otherwise install tkinter). The subprograms are largely python based
with a number of small bash programs for managing files and directories. 

This program currently contains a number of different sub-windows that are designed to help
you perform specific tasks. These currently include: HOME, PEPTIDE BUILDER, INPUT FILES, RUN MSA, CLUSTERING, GAUSSIAN SUBMISSION, and ACTIVE JOBS. The order of these options is not random and reflects the order of tasks necessary to complete a MSA job (ie. build your peptide --> specify your temperature scheme --> run MSA --> Cluster --> run QM calcs). 

The program contains a file, Tools, workup, and help option:
FILE 
--> GET AMINO ACID CHART FROM IMAGES FOLDER (USEFUL TO CHECK STRUCTURES) 
--> CHECK CURRENT WORKING DIRECTORY  
--> CHANGE CURRENT WORKING DIRECTORY
--> EXIT THE PROGRAM

Tools 
--> Filter --> FILTER A LIST OF FILES BY DIHEDRAL ANGLE OR IA DISTANCE (WRITES TO A NEW SET OF DIRECTORIES)
--> Dihedrals --> GENERATE PLOT OF TWO DIHEDRAL ANGLES WITH MOST VARIANCE (CURRENTLY BUGGY)

WORKUP 
--> WORKUP COMPLETED JOB AND MOVE TO NEW FOLDER TRANSFER OPEN OUTPUT FILE IN EXCEL

The program is stored in the GUI directory in AMBER24 and all subprograms used are stored in the GUI/SCRIPTS directory.

PLEASE ONLY RUN THE ui.py GUI PROGRAM IN THE GUI DIRECTORY!!!

A brief description of how to use the relevant sub-windows will be listed:

HOME --> This window just contains contact information for Bennett Clark (bwclark01@wm.edu)
Please feel free to reach out if something is not working or with any other questions.

PEPTIDE BUILDER --> This window allows you to seamlessly generate new peptides and run initial minimizations without having to directly interface with AMBER'S tleap program. It takes a string of capital letters as the peptide name. PLEASE USE THE THREE LETTER COMMON ABBREVIATIONS FOR EACH STD PEPTIDE AND PIP FOR PIPECOLIC ACID. This window will generate the peptide of interest in a new subdirectory with GUI/data. It will then run a hybrid steepest descent conjugated gradient geometry optimization and spit out all the necessary files to run simulated annealing on the peptide. 

The peptide builder window is also connected to visualized molecular dynamics, allowing you to visualize your output peptides with a simple button click. This is useful to verify that the structure is correct before running MSA. 

Currently, the peptide builder supports three "Non-Standard Residues": Pipecolic Acid and the COH and NH3 capping groups. If you are interested in adding more resides, consult the Amber Non-Standard Residues Tutorial online and on the Desktop of the PC in the front of lab. Then, add your new residue into the python script peptide_builder.py lookup dictionary.

INPUT FILES --> This window is where SANDER input files for simulated annealing are created.
The program takes two temperature points and a specific heating and cooling scheme and calculates
the appopriate heating and cooling points. This program recquires basefiles (02_Heat.in, 04_Cool.in,
and 03_Hold.in) DO NOT DELETE OR OVERWRITE THESE FILES. It also takes a name for input files, this 
is the same name that will be used to run MSA in the next window. You can now also generate plots of the heating and cooling curves by checking the plot box. 

The total simulation time can be changed by manually adjusting the length of 03_Hold.in. 

This window is designed to work in the GUI directory so ensure that you are in that directory before running. 

RUN MSA --> This window is responsible for running MSA simulations. Starting from the GUI directory, 
use the "Select Your Current Working Directory Button" to navigate to a desired directory. Ensure that
your directory of choice contains the following files: pap7, 01_Min.ncrst, and rst7 (these will be 
there if you used the in-built peptide builder!). Moving to this directory will copy the MSA script. 
Type a base input file name (same name from INPUT FILE generation), a desired number of simulated annealing runs, an output folder name (where your job will be sent), and a batch size (bigger the better!). Press RUN MSA. 

The window shows continuous feedback on the simulation. A typical simulation takes ~130 minutes for 
1000 runs. Once finished, you will a new folder with your chosen name in your directory containing pdb 
result files and a subfolder called "comfiles" with Gaussian input files. 

CLUSTERING --> This window is designed to help streamline clustering and should be used after MSA.
First choose your directory ("comfiles") for clustering starting from the GUI directory, and select your desired
clustering method. Running the program will generate a new subdirectory in comfiles with your given name 
containing the representative structures for each cluster. These structures can be submitted to Gaussian. Clustering time depends 
on algorithm and number of expected clusters, a good starting point is 100 clusters for 1000 files.

DBSCANS threshold should be tuned to the desired expected number of clusters. Note higher threshold for distances b/c
there are more interatomic distances than dihedral angles in a given molecule.  

Both clustering methods will provide a log file in the new directory containing information scraped from the clustering
run!

Current Functionality:
K-MEANS: Di Angle, IA Distance, Coordinates 
DBSCANS: Di Angle, IA Distance, Coordinates

We have added the option to perform PCA on data before running. It is recommended when clustering with interatomic distances as it decreases the redundant dimensionality issues. We have also added silhoutte scores (a measure of cluster separabillity), inertia (a measure of cluster compactness), and sphericity (a measure of cluster shape) to clustering output files. Use these to verify that the run worked correctly! Inertia values should be close to 0, silhoutte scores close to 1, and sphericity close to 1. Though these depend on the metric used (coordinates have very high inertia but still cluster well!). 

*DO NOT USE PCA ON COORDINATE BASED JOBS AS THE ALGORITHM HAS NOT BEEN DESIGNED TO HANDLE FEATURES OF MORE THAN 1 DIMENSION*

By repeating the algorithm and choosing the run with the best score, clustering performance can be improved. Increase algorithm iterations in the Run Count Box!

SUBMIT TO GAUSSIAN --> This window contains a thread based queuing system for Gaussian Jobs. It takes a basefilename that's contained in each of your MSA/Clustering Output Job lists (ie. "sortfiles", "afiles"), finds all subfiles whose name contains that basename (ie. afilesaa, afilesab, etc), and pushes them into a python based queue. A new thread is started and the first list of 50 input files (ie. afilesaa) is pushed from the Queue and submitted to Gaussian. Once complete, the thread is killed and a new thread is started for next 50 input files (ie. afilesab). The process will continue until every jobfile in the Queue has been pushed to Gaussian. 

Issues: 
1. if an input file crashes in Gaussian it can take a long time/forever for the thread to die and the next job to be pushed to the Queue.  

2. Charged Dipeptides Don't automatically get charge in afiles use this command to fix: sed -i 's/^[[:space:]]*0[[:space:]]\+1/ 1 1/' *.com
For more information on individual scripts check out the 0README document in the scripts folder!

3. File Extraction --> Still Manual ATM :: 
USE : bash ~/amber24/GUI/SCRIPTS/file_extract b a

POTENTIAL NEW FEATURES FOR 0.5:
status - diff (1-5) - description
  [ ] - 4 - Option to open new windows under File (ie. File --> New MSA Window)
  [X] - 2 - Random Clustering for Testing Purposes 
  [ ] - 2 - Visualize Centroids in PCA1/PCA2
  [ ] - 5 - Generate command line tools to use UI functions
  [X] - 3 - Added Filtering Under Tools Icon
  [X] - 3 - Fixed Dihedral Angles Bug
  [ ] - 4 - MD Energies Integration with a sort option
  [X] - 2 - Hyperparameter optimization for K-means/DBSCANs
  [ ] - 3 - Perform more extensive testing of MSA/Clustering 
  [X] - 2 - Fixed Filtering Bug that Led to Angles not being filtered correctly
  [ ] - 4 - Protonater to protonate simulated annealing outputs?
