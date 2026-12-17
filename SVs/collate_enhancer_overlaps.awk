#!/bin/awk -f
#This script takes the output of bedtools intersect -wo -a [SV BED] -b [gene-enhancer link BED]
# and collates all output lines corresponding to the same variant/SV into a single line with
# comma-separated lists of target genes, cell types, and relative enhancer locations, if
# available. If BED format is selected for the output, these lists can be matched up one-to-one
# with each other to reproduce the original set of separate BED lines. If TSV format is selected,
# the lists will be filtered such that they become non-redundant lists, but no longer have a
# one-to-one mapping with each other. This is more useful when you care about these column lists
# independent of one another (e.g. just want a list of target genes for a given enhancer
# overlapping a particular SV).
#Options:
# src:       Gene-enhancer link source name
#            e.g. ABC, Roadmap, EpiMap, rE2G
#            (default: ABC)
# n_sv_cols: Number of input columns representing the SV (and not the enhancer)
#            (default: 4)
# outfmt:    Output format
#            Either BED or TSV
#            (default: BED)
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
   #Define the column index offset until the start of the gene-enhancer link columns:
   if (length(n_sv_cols) == 0) {
      n_sv_cols=4;
   };
   #Define the column indices for the target gene (tgt), cell type (cell), and
   # enhancer location relative to target gene (loc) (e.g. "genic" or "promoter",
   # though perhaps other values):
   if (tolower(src) == "abc") {
      tgt=n_sv_cols+4;
      cell=n_sv_cols+6;
      loc=n_sv_cols+7;
   } else if (tolower(src) == "roadmap") {
      tgt=n_sv_cols+4;
      cell=n_sv_cols+7;
      loc=n_sv_cols+8;
   } else if (tolower(src) == "epimap") {
      tgt=n_sv_cols+4;
      cell=n_sv_cols+6;
      loc="";
   } else if (tolower(src) == "re2g") {
      tgt=n_sv_cols+4;
      cell=n_sv_cols+6;
      loc="";
   };
   #Pick the output format:
   if (length(outfmt) == 0) {
      outfmt="BED";
      print "No output format (outfmt) specified, defaulting to BED." > "/dev/stderr";
   };
   if (toupper(outfmt) != "BED" && toupper(outfmt) != "TSV") {
      print "Invalid output format (outfmt), must be either BED or TSV. Quitting." > "/dev/stderr";
      exit 3;
   };
   previd="";
   PROCINFO["sorted_in"]="@ind_str_asc";
}
#The input file is the output of bedtools intersect -wo -a [SV BED] -b [gene-enhancer link BED]:
{
   #Compose an ID for the variant/SV for the collated per-SV output record:
   id=$1 OFS $2 OFS $3 OFS $4;
   #Upon transition between variants/SVs, output the collated record:
   if (id != previd) {
      if (previd != "") {
         if (toupper(outfmt) == "TSV") {
            #For TSV output format, generate non-redundant target gene, cell type, and relative
            # enhancer location lists based on the arrays:
            n=split(previd, a, OFS);
            m=split(a[4], b, ";");
            svtype=b[1];
            sub("SVTYPE=", "", svtype);
            svlen=b[2];
            sub("SVLEN=", "", svlen);
            #Use 1-based indexing for variant start in TSV format:
            prefix=a[1] OFS a[2]+1 OFS svtype OFS svlen;
            targets="";
            for (t in targetarr) {
               targets=targets","t;
            };
            celltypes="";
            for (c in celltypearr) {
               celltypes=celltypes","c;
            };
            locs="";
            for (l in locarr) {
               locs=locs","l;
            };
         } else {
            prefix=previd;
         };
         #Put the lists into the columns after the variant/SV ID columns and output one record
         # per variant/SV:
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
   #Compile the target, cell-type, and relative location lists for BED output format,
   # and also add them to arrays so that we can compose non-redundant lists for TSV
   # output format:
   targets=targets","$tgt;
   targetarr[$tgt]+=1;
   celltypes=celltypes","$cell;
   celltypearr[$cell]+=1;
   if (loc != "") {
      locs=locs","$loc;
      locarr[$loc]+=1;
   };
   previd=id;
}
END{
   #Remember to output the last collated per-SV record:
   if (previd != "") {
      if (toupper(outfmt) == "TSV") {
         #For TSV output format, generate non-redundant target gene, cell type, and relative
         # enhancer location lists based on the arrays:
         n=split(previd, a, OFS);
         m=split(a[4], b, ";");
         svtype=b[1];
         sub("SVTYPE=", "", svtype);
         svlen=b[2];
         sub("SVLEN=", "", svlen);
         #Use 1-based indexing for variant start in TSV format:
         prefix=a[1] OFS a[2]+1 OFS svtype OFS svlen;
         targets="";
         for (t in targetarr) {
            targets=targets","t;
         };
         celltypes="";
         for (c in celltypearr) {
            celltypes=celltypes","c;
         };
         locs="";
         for (l in locarr) {
            locs=locs","l;
         };
      } else {
         prefix=previd;
      };
      #Put the lists into the columns after the variant/SV ID columns and output one record
      # per variant/SV:
      suffix=substr(targets, 2) OFS substr(celltypes, 2);
      if (loc != "") {
         suffix=suffix OFS substr(locs, 2);
      };
      print prefix, suffix;
   };
}
