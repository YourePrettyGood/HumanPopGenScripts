#!/bin/awk -f
#This script takes the output of bcftools query -H -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/ID\n' on
# a VCF with PanGenie-style INFO/ID (i.e. [CHROM]-[POS]-[SVTYPE]-[NODETRAVERSAL]-[SVLEN]) in order
# to generate a TSV with SVTYPE and SVLEN columns to use to annotate the original VCF with these
# tags.
#The original purpose of this script was to prepare a PanGenie-style VCF for VEP annotation, since
# VEP annotations for structural variants require INFO/SVTYPE and INFO/SVLEN tags for proper
# function. For example, neither the feature_truncation nor feature_elongation consequences are ever
# emitted unless these two INFO tags are present.
#See https://www.ensembl.info/2020/03/27/cool-stuff-the-ensembl-vep-can-do-annotating-structural-variants/
#Known issues:
#We don't do anything fancy with the SVTYPE provided by the PanGenie prep pipeline, so "COMPLEX" is
# used when found in the input, despite not being recognized by the VCF spec. Hopefully VEP doesn't
# mind.
BEGIN{
   FS="\t";
   OFS=FS;
}
NR==1{
   if (!($1 ~ /^#/)) {
      print "Input file appears to be missing a header. Make sure the bcftools query call includes -H to print a header. Quitting." > "/dev/stderr";
      exit 2;
   };
   for (i=1; i<=NF; i++) {
      #The entire header line gets prefixed with "# ":
      sub("#[ ]?", "", $i);
      #Each column name is prefixed with it's 1-based index in brackets:
      gsub("[[0-9]+]", "", $i);
      #Map column name to column index:
      cols[$i]=i;
   };
   if (!("CHROM" in cols && "POS" in cols && "REF" in cols && "ALT" in cols && "ID" in cols)) {
      print "Input is missing one of the required columns: CHROM, POS, REF, ALT, and INFO/ID. Quitting." > "/dev/stderr";
      exit 2;
   };
   print "CHROM", "POS", "REF", "ALT", "SVTYPE", "SVLEN";
}
NR>1{
   n=split($cols["ID"], a, "-");
   chrom=a[1];
   pos=a[2];
   svtype=a[3];
   svlen=a[5];
   if (svtype != "SNV") {
      print $cols["CHROM"], $cols["POS"], $cols["REF"], $cols["ALT"], svtype, svlen;
   };
}
