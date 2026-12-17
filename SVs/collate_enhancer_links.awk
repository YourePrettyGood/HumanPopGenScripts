#!/bin/awk -f
#Similar to collate_enhancer_overlaps.awk, this script collates the target genes and cell types
# (and possibly relative enhancer locations) for each enhancer in the input BED such that the
# output consists of one line per enhancer with semicolon-separated lists of target genes, cell
# types, and relative enhancer locations (if available).
#This script is intended to perform the collation up front so that bedtools intersect performs
# less work. This is especially useful for incredibly dense gene-enhancer link maps like rE2G
# (Gschwind et al. 2026), where there are hundreds of millions of records in the input, but
# this can be consolidated down to millions.
#Critically, the input MUST be sorted, or else the collation fails in funky ways.
#Rather than the BED vs. TSV "outfmt" distinction of collate_enhancer_overlaps.awk, here we
# use the option "nonredundant" to indicate whether the target gene, cell type, and relative
# enhancer location lists are collapsed into non-redundant lists, or retained as full
# one-to-one mappings.
#Options:
# src:          Gene-enhancer link source name
#               e.g. ABC, Roadmap, EpiMap, rE2G
#               (default: ABC)
# nonredundant: Whether target gene, cell type, and relative enhancer location lists should
#               be rendered non-redundant (and thus no longer one-to-one with the input)
#               (default: 0, i.e. retain one-to-one mapping)
BEGIN{
   FS="\t";
   OFS=FS;
   #Determine the gene-enhancer link source:
   if (length(src) == 0) {
      src="ABC";
      print "No enhancer src ID provided, defaulting to ABC gene-enhancer link column indices." > "/dev/stderr";
   };
   if (tolower(src) != "abc" && tolower(src) != "roadmap" && tolower(src) != "epimap" && tolower(src) != "re2g") {
      print "Invalid enhancer src ID provided. Quitting." > "/dev/stderr";
      exit 2;
   };
   #Define the column indices for the target gene (tgt), cell type (cell), and
   # enhancer location relative to target gene (loc) (e.g. "genic" or "promoter",
   # though perhaps other values):
   if (tolower(src) == "abc") {
      tgt=4;
      cell=6;
      loc=7;
   } else if (tolower(src) == "roadmap") {
      tgt=4;
      cell=7;
      loc=8;
   } else if (tolower(src) == "epimap") {
      tgt=4;
      cell=6;
      loc="";
   } else if (tolower(src) == "re2g") {
      tgt=4;
      cell=6;
      loc="";
   };
   #Whether to deduplicate the collated lists:
   if (length(nonredundant) == 0) {
      nonredundant=0;
      print "nonredundant not specified, defaulting to retaining one-to-one mapping of lists to input records." > "/dev/stderr";
   };
   previd="";
   PROCINFO["sorted_in"]="@ind_str_asc";
}
#The input file is a gene-enhancer link BED:
{
   #Compose an ID for the enhancer for the collated per-enhancer output record:
   id=$1 OFS $2 OFS $3;
   #Upon transition between enhancers, output the collated record:
   if (id != previd) {
      if (previd != "") {
         prefix=previd;
         if (nonredundant > 0) {
            #Generate non-redundant target gene, cell type, and relative enhancer location lists
            # based on the arrays:
            targets="";
            for (t in targetarr) {
               targets=targets";"t;
            };
            celltypes="";
            for (c in celltypearr) {
               celltypes=celltypes";"c;
            };
            locs="";
            for (l in locarr) {
               locs=locs";"l;
            };
         };
         #Put the lists into the columns after the enhancer ID columns and output one record
         # per enhancer:
         suffix=substr(targets, 2) OFS substr(celltypes, 2);
         if (loc != "") {
            suffix=suffix OFS substr(locs, 2);
         };
         print prefix, suffix;
      };
      targets="";
      delete targetarr;
      celltypes="";
      delete celltypearr;
      locs="";
      delete locarr;
   };
   #Compile the target, cell-type, and relative location lists, and also add them to arrays so
   # that we can compose non-redundant lists:
   targets=targets";"$tgt;
   targetarr[$tgt]+=1;
   celltypes=celltypes";"$cell;
   celltypearr[$cell]+=1;
   if (loc != "") {
      locs=locs";"$loc;
      locarr[$loc]+=1;
   };
   previd=id;
}
END{
   #Remember to output the last collated enhancer record:
   if (previd != "") {
      prefix=previd;
      if (nonredundant > 0) {
         #Generate non-redundant target gene, cell type, and relative enhancer location lists
         # based on the arrays:
         targets="";
         for (t in targetarr) {
            targets=targets";"t;
         };
         celltypes="";
         for (c in celltypearr) {
            celltypes=celltypes";"c;
         };
         locs="";
         for (l in locarr) {
            locs=locs";"l;
         };
      };
      #Put the lists into the columns after the enhancer ID columns and output one record
      # per enhancer:
      suffix=substr(targets, 2) OFS substr(celltypes, 2);
      if (loc != "") {
         suffix=suffix OFS substr(locs, 2);
      };
      print prefix, suffix;
   };
}
