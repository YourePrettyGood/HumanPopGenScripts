#!/bin/awk -f
#This script takes in a file of samples to exclude (one ID per line) and a sample
# metadata file in tab-separated format (with header), and outputs a space-separated
# file (no header) with three columns: sample ID, population label, and a boolean
# 0 or 1 as to whether to include the sample in SOURCEFIND analyses.
#Samples in the first file will be marked as 0 in this third column, all others will
# be marked as 1.
#This is the format expected by SOURCEFIND for the --idfile argument (or the
# input.file.ids parameter line in the --parameters file), and possibly also
# by GLOBETROTTER and fastGLOBETROTTER.
#Options:
# samplecol:  Name of the sample ID column in the metadata file
#             (default: SampleID)
# popcol:     Name of the population label column in the metadata file
BEGIN{
   FS="\t";
   OFS=" ";
   if (length(samplecol) == 0) {
      print "No samplecol provided. Defaulting to SampleID." > "/dev/stderr";
      samplecol="SampleID";
   };
   if (length(popcol) == 0) {
      print "Please provide the name of the population column in the metadata file. Quitting." > "/dev/stderr";
      exit 2;
   };
   #Keep track of which file we're on:
   filenum=0;
}
FNR==1{
   filenum+=1;
}
#First file is the samples to exclude:
filenum==1{
   to_exclude[$1]=1;
}
#Second file is the metadata file:
filenum==2&&FNR==1{
   #Check the header for necessary columns:
   for (i=1; i<=NF; i++) {
      cols[$i]=i;
   };
   if (!(samplecol in cols && popcol in cols)) {
      print "Metadata file "FILE" is missing one or more of the expected columns: "samplecol" and "popcol". Please check that you input the correct file. Quitting." > "/dev/stderr";
      exit 3;
   };
}
filenum==2&&FNR>1{
   if ($cols[samplecol] in to_exclude) {
      keep=0;
   } else {
      keep=1;
   };
   print $cols[samplecol], $cols[popcol], keep;
}
