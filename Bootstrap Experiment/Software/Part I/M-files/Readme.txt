
Bootstrap data generation:

Here are the M-files to process the sinogram bootstrap replicates.

test1.m: script which processes the data in order to compare two methods (according to the protocol described in the experiment documentation).
test2.m: script which processes the data in order to compare them to facts of reference about sinogram's properties (see the documentation).
data_processing_sino.m, data_processing_sino2.m: Just read the files and extract information, to be processed by the programs described above.
Wilcoxon_test.m: function that performs the wilcoxon test on two empirical distributions.
chi2_test.m: function that performs the chi2 test on a theoretical and a empirical distribution.

