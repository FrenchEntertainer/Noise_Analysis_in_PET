
	PET Noise Experiment

Here are the programs with their source code to produce bootstrap replicates of list-mode data. 
The specific files for each of the method are grouped in individual folders, whereas the common files are put in \Shared Files.

The code is completely based on Condorde's histrogramming code. The few lines that I have added are indicated by a comment beginnning with 'Aurelien'.
The arguments for the command line are also the same, I have only added one option -J number of prompt events, number of random events, which enables me to create #
the data structure with the correct size before reading the list-mode data. This means that you have to construct one sinogram before starting 
creating the bootstrap replicates, just to know the total number of events.

Aurelien Louis (aurelien.louis@polytechnique.org)
   
