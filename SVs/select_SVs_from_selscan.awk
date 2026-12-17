#!/bin/awk -f
#This script takes in the output of a selection scan like pbs_cli.py on a VCF of SVs
# (e.g. a multi-sample VCF produced by PanGenie, or a multi-sample pangenome VCF)
# and filters the variants by length and a thresholding column. The thresholding is
# currently hard-coded to be an upper threshold, since it has been used on a derivative
# of the output of pbs_cli.py that includes p-value and lFDR columns based on
# comparison to neutral simulations, so threshcol could be set to one of the lFDR or
# psim columns, and threshcol < thresh would test for significance at the thresh level.
#In the future I might add the ability to flip the sign of the filter, since this could
# be used to threshold on other statistics where larger values are the target (e.g.
# raw PBS, PBS_{n1}, or PBE values).
#The input must contain a header line with columns "CHROM", "POS", "ID", and the
# threshcol column. The variant IDs are assumed to follow the PanGenie scheme of
# [CHROM]-[POS]-[SVTYPE]-[NODEPATH]-[SVLEN]
# where [SVLEN] is always positive, and [NODEPATH] is ignored.
#The output of this script is a set of SVs in TSV format with the following columns:
# 1) CHROM
# 2) POS
# 3) SVTYPE
# 4) SVLEN
# 5) threshcol value
# 6) ID
#This output does contain a header line.
#Options:
# threshcol: Column name of the input to use for filtering SVs
#            e.g. lFDR_OCN_BKA for the lFDR calculated for the Baining-Kagat
#            (required)
# thresh:    Threshold value to use for filtering, i.e. output if threshcol < thresh
#            (default: 1, but you probably want to set this lower)
# minlen:    Minimum SV length to retain, i.e. output if SVLEN >= minlen
#            (default: 0, so do not filter by length)
BEGIN{
   FS="\t";
   OFS=FS;
   if (length(threshcol) == 0) {
      print "No thresholding column name (threshcol) provided. Quitting." > "/dev/stderr";
      exit 2;
   };
   if (length(thresh) == 0) {
      thresh=1;
      print "No threshold (thresh) value provided, using "threshcol" < 1 by default." > "/dev/stderr";
   };
   if (length(minlen) == 0) {
      minlen=0;
   };
}
NR==1{
   for (i=1; i<=NF; i++) {
      #Remove any "#" prefixed to the header line:
      if (i == 1) {
         sub("#", "", $i);
      };
      cols[$i]=i;
   };
   if (!("CHROM" in cols)) {
      print "Missing CHROM column from input. Quitting." > "/dev/stderr";
      exit 3;
   };
   if (!("POS" in cols)) {
      print "Missing POS column from input. Quitting." > "/dev/stderr";
      exit 4;
   };
   if (!("ID" in cols)) {
      print "Missing ID column from input. Quitting." > "/dev/stderr";
      exit 5;
   };
   if (!(threshcol in cols)) {
      print "Missing "threshcol" column from input. Quitting." > "/dev/stderr";
      exit 6;
   };
   #Print the header:
   print "CHROM", "POS", "SVTYPE", "SVLEN", threshcol, "ID";
}
NR>1{
   #Only consider variants passing the threshold:
   if ($cols[threshcol] != "NA" && $cols[threshcol] != "." && $cols[threshcol] < thresh) {
      #Splitting ID assuming minigraph-cactus/PanGenie variant IDs:
      n=split($cols["ID"], idparts, "-");
      svtype=idparts[3];
      svlen=idparts[5];
      if (svlen >= minlen) {
         print $cols["CHROM"], $cols["POS"], svtype, svlen, $cols[threshcol], $cols["ID"];
      };
   };
}
