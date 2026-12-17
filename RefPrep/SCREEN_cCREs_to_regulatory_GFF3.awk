#!/bin/awk -f
#This script performs a rudimentary reformatting of the ENCODE SCREEN cCRE BED
# to a GFF3 that should be compatible with Ensembl VEP's --regulatory_gff3
# option.
#The SCREEN categories for cCREs don't quite map one-to-one to Sequence
# Ontology terms, so this is the best I could come up with on short notice.
BEGIN{
   FS="\t";
   OFS=FS;
   if (length(src) == 0) {
      print "No src provided for second column of output GFF3, cannot proceed. Quitting." > "/dev/stderr";
      exit 2;
   };
   #Print some basic GFF3 header lines:
   print "##gff-version 3";
}
{
   feature="";
   if ($6 == "PLS") {
      feature="promoter";
   } else if ($6 == "pELS" || $6 == "dELS") {
      feature="enhancer";
   } else if ($6 == "CA-CTCF") {
      feature="CTCF_binding_site";
   } else if ($6 == "TF" || $6 == "CA-TF") {
      feature="TF_binding_site";
   } else if ($6 == "CA" || $6 == "CA-H3K4me3") {
      feature="open_chromatin_region";
   };
   print $1, src, feature, $2+1, $3, ".", ".", ".", "ID="$5;
}
