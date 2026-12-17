#!/bin/awk -f
#This script takes in a GFF3 annotation and attempts some simple
# reformatting to render it compatible with bcftools csq.
#This includes:
# 1) The "ID" tag for gene records must be prefixed with "gene:"
# 2) The "Parent" tag for transcript records must be adjusted to
#    account for the "gene:" prefix of #1
# 3) The "ID" tag for transcript records must be prefixed with
#    "transcript:"
# 4) The "Parent" tag for any other record (e.g. exon, CDS) must be
#    adjusted to account for the "transcript:" prefix of #3
# 5) The "gene_biotype" tag must be renamed to just "biotype"
# 6) The "transcript_biotype" tag must be renamed to just "biotype"
# 7) Any instance of biotype "lnc_RNA" must be changed to "lncRNA"
# 8) Any instance of biotype "vault_RNA" must be changed to "vaultRNA"
# 9) Any instance of biotype "[CDJV]_gene_segment" must be changed to "IG_[CDJV]"
#The reformatting is generally based on the T2T-CHM13v2.0 LiftOff
# annotations, so the code probably won't work for any arbitrary
# annotation.
BEGIN{
   FS="\t";
   OFS=FS;
}
#Carry over header lines verbatim:
/^#/{
   print;
}
#Adjust the GFF3 records to fit bcftools csq's parser expectations:
!/^#/{
   if ($3 == "gene") {
      sub("ID=", "ID=gene:", $9);
      sub("gene_biotype=", "biotype=", $9);
   } else if ($3 == "transcript") {
      sub("ID=", "ID=transcript:", $9);
      sub("Parent=", "Parent=gene:", $9);
      sub("transcript_biotype=", "biotype=", $9);
   } else {
      sub("Parent=", "Parent=transcript:", $9);
      sub("transcript_biotype=", "biotype=", $9);
   };
   sub("biotype=lnc_RNA", "biotype=lncRNA", $9);
   sub("biotype=vault_RNA", "biotype=vaultRNA", $9);
   sub("biotype=C_gene_segment", "biotype=IG_C", $9);
   sub("biotype=D_gene_segment", "biotype=IG_D", $9);
   sub("biotype=J_gene_segment", "biotype=IG_J", $9);
   sub("biotype=V_gene_segment", "biotype=IG_V", $9);
   print $0;
}
