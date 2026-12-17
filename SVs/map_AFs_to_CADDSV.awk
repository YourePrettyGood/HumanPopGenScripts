#!/bin/awk -f
#This script takes the output of CADD-SV (caddsv --seqresolved, particularly the TSV in
# the scored subdirectory of the output), a BED file of the input SVs as lifted from
# T2T-CHM13v2.0 to hg38 (including a column of the SV ID in T2T-CHM13v2.0 coordinates),
# and a TSV of SVs in T2T-CHM13v2.0 coordinates along with columns for allele frequencies
# in any number of populations or regions, and outputs a TSV of the SVs with allele
# frequencies as well as CADD-SV scores, all back in the original T2T-CHM13v2.0 coordinates.
#It is fairly custom code intended to address the issue of mapping CADD-SV scores (which
# are necessarily in hg38 coordinates) back to another assembly's coordinates and joining
# those scores with any additional columns in the original coordinates, ignoring any SVs
# that did not survive the liftOver process.
BEGIN{
   FS="\t";
   OFS=FS;
   #Format string for the set of CADD-SV scores:
   score_strfmt=sprintf("%%s%s%%s%s%%s%s%%s", OFS, OFS, OFS);
   #Diagnostic counts of mapping successes and failures:
   n_mapped=0;
   n_noscore=0;
   n_nolift=0;
   #Keep track of which file we're on:
   filenum=0;
}
#Keep track of which file we're on:
FNR==1{
   filenum+=1;
   #1-based index of the SV input to CADD-SV:
   caddsv_idx=0;
}
#First file is the CADD-SV seqresolved scores TSV file:
filenum==1&&/^#chr/{
   #Read the header line and check that the necessary score columns exist:
   for (i=1; i<=NF; i++) {
      caddsv_cols[$i]=i;
   };
   if (!("CADD-SV_PHRED" in caddsv_cols && "CADD-SV_score" in caddsv_cols && "CADD-SV-SR_PHRED" in caddsv_cols && "CADD-SV-SR_score" in caddsv_cols)) {
      print "First file (CADD-SV seqresolved scores TSV file "FILENAME") is missing one of the four necessary CADD-SV score columns: CADD-SV_PHRED, CADD-SV_score, CADD-SV-SR_PHRED, and CADD-SV-SR_score. Quitting." > "/dev/stderr";
      exit 2;
   };
}
#Store the scores as an OFS-separated string:
filenum==1&&!/^#/{
   caddsv_idx+=1;
   caddsv_scores[caddsv_idx]=sprintf(score_strfmt, $caddsv_cols["CADD-SV_PHRED"], $caddsv_cols["CADD-SV_score"], $caddsv_cols["CADD-SV-SR_PHRED"], $caddsv_cols["CADD-SV-SR_score"]);
}
#Second file is the SV BED with partial IDs lifted to hg38:
filenum==2&&!/^#/{
   caddsv_idx+=1;
   #Keep track of previously-seen partial IDs:
   svid_count[$6]+=1;
   #Map augmented partial IDs to CADD-SV input indices:
   svid_to_idx[$6"_"svid_count[$6]]=caddsv_idx;
}
#Third file is the output from select_SVs_wAFs.awk in T2T-CHM13v2.0 coordinates:
filenum==3&&FNR==1{
   #Store the column names in case they're out of order:
   for (i=1; i<=NF; i++) {
      cols[$i]=i;
   };
   #Check that the necessary columns exist for constructing the partial SV ID:
   if (!("CHROM" in cols && "POS" in cols && "SVTYPE" in cols && "SVLEN" in cols)) {
      print "Third file (output of select_SVs_wAFs.awk "FILENAME") is missing one of the four necessary columns: CHROM, POS, SVTYPE, and SVLEN. Quitting." > "/dev/stderr";
      exit 3;
   };
   #Print the augmented header line:
   print $0, "CADD-SV_PHRED", "CADD-SV_score", "CADD-SV-SR_PHRED", "CADD-SV-SR_score";
}
filenum==3&&FNR>1{
   #Determine the augmented partial SV ID:
   svid=sprintf("%s-%s-%s-%s", $cols["CHROM"], $cols["POS"], $cols["SVTYPE"], $cols["SVLEN"]);
   svid_count_orig[svid]+=1;
   aug_svid=svid"_"svid_count_orig[svid];
   #Print the augmented line if the SV survived liftOver:
   if (aug_svid in svid_to_idx) {
      if (svid_to_idx[aug_svid] in caddsv_scores) {
         print $0, caddsv_scores[svid_to_idx[aug_svid]];
         n_mapped+=1;
      } else {
         n_noscore+=1;
      };
   } else {
      n_nolift+=1;
   };
}
END{
   print "# SVs mapped: "n_mapped", # SVs no score: "n_noscore", # SVs unlifted: "n_nolift > "/dev/stderr";
}
