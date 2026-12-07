#!/bin/awk -f
#This script is meant to be a more flexible equivalent to ChromoPainterOutputSum.pl provided
# in the fastGLOBETROTTER repository. The script takes in one or more of the
# *chunklengths.out or *chunklengths.txt files output by ChromoPainter or SparsePainter
# (or the output of gzip -dc on multiple *chunklengths.txt.gz files) and produces
# the element-wise sums of the matrices. This step is required to produce the "copy vector"
# input file required by fastGLOBETROTTER.
#One step is added beyond the element-wise sums:
# Chunk lengths are also summed across the haplotypes of an individual per donor/surrogate.
#At the moment, all input files must contain exactly the same donor/surrogate populations
# (i.e. the same column names) and exactly the same haplotype IDs (i.e. the same row names).
#Removing the order check lines would enable use with files where the population columns
# are permuted (but otherwise match).
#Options:
# dest: The destination for the output file, which determines the first column's name.
#       If set to "SOURCEFIND", the first column's name will be "Recipient", otherwise
#       it will be "indnames" like the input. "GLOBETROTTER" and "fastGLOBETROTTER"
#       are aliases for "SOURCEFIND" here in that they give the same result.
BEGIN{
   if (length(precision) == 0) {
      precision=3;
   };
   precision=int(precision);
   if (precision < 0) {
      print "Invalid precision ("precision") specified, must be non-negative integer. Quitting." > "/dev/stderr";
      exit 2;
   };
   n_hap=0;
   n_ind=0;
   n_pop=0;
   n_file=0;
}
#Get the donor/surrogate populations from the first line of each file, which starts with "indnames":
/^indnames/{
   #Increment the file number every time we see a header line:
   n_file+=1;
   #Excepting the check below, allow the order of populations to vary between input files:
   delete pops;
   #Parse the donor/surrogate populations from the header line:
   for (i=2; i<=NF; i++) {
      if (NR==1) {
         #Store the order of the populations from the first input file:
         n_pop+=1;
         poporder[$i]=i;
      } else {
         #Check for mismatches in population or order between first and subsequent input files:
         if (!($i in poporder)) {
            print "Population "$i" not found in first input file but found in subsequent input files. These files are mismatched, cannot proceed. Quitting." > "/dev/stderr";
            exit 2;
         } else if (i != poporder[$i]) {
            print "Population "$i" found in first input file as column "poporder[$i]", but in subsequent input file as column "i". These files are mismatched, cannot proceed. Quitting." > "/dev/stderr";
            exit 3;
         };
      };
      #Map column index to population name for the current input file:
      pops[i]=$i;
   };
}
#Get the haplotype IDs and chunk lengths from each input file:
!/^indnames/{
   #Get the individual ID from the haplotype ID:
   n_hap_parts=split($1, hap_parts, "_");
   ind_id=hap_parts[1];
   for (i=2; i<n_hap_parts; i++) {
      ind_id=ind_id"_"hap_parts[i];
   };
   #Store the order of haplotypes and individuals for checking across input files and so that the
   # order of the output file is consistent:
   if (n_file == 1) {
      n_hap+=1;
      haporder[$1]=n_hap;
      if (!(ind_id in indorder)) {
         n_ind+=1;
         indorder[ind_id]=n_ind;
      };
   };
   #Sum chunk lengths across haplotypes for a given individual and donor/surrogate population:
   if ($1 in haporder) {
      for (i=2; i<=NF; i++) {
         chunklens[ind_id, pops[i]]+=$i;
      };
   } else {
      print "Haplotype "$1" missing from first input file but found in subsequent input file. These files are mismatched, cannot proceed. Quitting." > "/dev/stderr";
      exit 4;
   };
}
END{
   PROCINFO["sorted_in"]="@val_num_asc";
   #Output the header line:
   if (tolower(dest) == "sourcefind" || tolower(dest) == "globetrotter" || tolower(dest) == "fastglobetrotter") {
      printf "Recipient";
   } else {
      printf "indnames";
   };
   for (p in poporder) {
      printf " %s", p;
   };
   printf "\n";
   #Output the chunk length lines, one per individual:
   chunkfmt=sprintf(" %%.%uf", precision);
   for (i in indorder) {
      printf "%s", i;
      for (p in poporder) {
         #We hard-code 3 digits of precision after the decimal, since that's the input precision:
         printf chunkfmt, chunklens[i, p];
      };
      printf "\n";
   };
}
