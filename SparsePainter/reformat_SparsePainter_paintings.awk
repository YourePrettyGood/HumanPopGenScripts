#!/bin/awk -f
#This script takes a SparsePainter painting output file (*.sample.txt.gz
# decompressed) twice and reformats it to be compatible with the format
# expected by GLOBETROTTER/fastGLOBETROTTER.
#Frustratingly, SparsePainter paintings aren't directly compatible with
# GLOBETROTTER/fastGLOBETROTTER. Compatibility issues include the lack of
# an initial line specifying details of the ChromoPainter run including
# the number of samples, which gets parsed out by both the C++ and R code
# of GLOBETROTTER and fastGLOBETROTTER (in two different ways...); also,
# the prefix for painting lines, where SparsePainter prefixes a painted
# haplotype block with [SampleID]_[#] where [#] is 0 or 1 for the haplotype,
# whereas GLOBETROTTER/fastGLOBETROTTER expects HAP [#] [id] where [#] is
# 1 or 2 for the haplotype and [id] is the sample ID from the idfile.
#Furthermore, each sample painting is supposed to start with a 1-based index
# of the painting, but SparsePainter entirely forgets this prepended index.
#We need to pass the painting file in twice, as the first pass needs to
# count the number of paintings per haplotype to set nsamples in the initial
# line, which we wouldn't know at the start without a first pass.
BEGIN{
   FS=" ";
   OFS=FS;
   nsmpl=0;
   npaint=0;
   nother=0;
   nsites=0;
}
FNR==NR{
   if (NF == 1) {
      nsmpl+=1;
   } else {
      if (nsites == 0) {
         nsites=NF;
      };
      if (NF == nsites) {
         npaint+=1;
      } else {
         if (debug > 1) {
            print ""NF"!="nsites" for line "FNR": "$0 > "/dev/stderr";
         };
         nother+=1;
      };
   };
}
FNR<NR&&FNR==1{
   if (nother > 0) {
      print "There seem to be "nother" lines with > 1 columns but not "nsites" columns. This suggests a malformatted input. Quitting." > "/dev/stderr";
      exit 3;
   };
   n_paint_per_smpl = npaint / nsmpl;
   if (n_paint_per_smpl != int(n_paint_per_smpl)) {
      print "Somehow the input has different numbers of paintings per sample/haplotype ("n_paint_per_smpl" on average). Quitting." > "/dev/stderr";
      exit 4;
   };
   #Very confusingly, nsamples needs to be set to the number of paintings
   # per individual/sample:
   print "EM_iter = NA (N_e = NA / copy_prop = NA / mutation = NA / mutationGLOBAL = NA), nsamples = "n_paint_per_smpl", N_e_start = NA, region_size = NA, haplotype dataset = NA, genmap dataset = NA, pop-list dataset = NA, id-label dataset = NA";
}
FNR<NR{
   if (NF == 1) {
      n=split($1, hapid_parts, "_");
      hap_idx=hapid_parts[n]+1;
      smpl_id="";
      for (i=1; i<n; i++) {
         smpl_id=smpl_id"_"hapid_parts[i];
      };
      smpl_id=substr(smpl_id, 2);
      print "HAP "hap_idx" "smpl_id;
      paint_idx=0;
   } else {
      paint_idx+=1;
      print paint_idx" "$0;
   };
}
