#!/bin/awk -f
#This script takes in the idfile for SOURCEFIND and a bunch of variables and generates
# the parameter file for SOURCEFIND.
#One big assumption made here is that copyvector.popnames, surrogate.popnames, and
# target.popnames are all intended to be the same.
#The output of SOURCEFIND will be P * (nsample * thin + burnin + 1) rows and P+2 columns
#Options:
# selfcopy:    Is self-copying allowed in the target population? 0 or 1
# numsurr:     Maximum number of surrogates used to form target group per MCMC iteration
#              (default: 2, but this default probably sucks for real data)
# meansurr:    Expected number of surrogates used to form target group (mean of Poisson prior)
#              (default: 2, must be <= numsurr)
# chunkfile:   Path to the combined chunklength.txt.gz file to use as input.file.copyvectors
#              (required)
# output:      Output file name/path for SOURCEFIND
#              (required)
# granularity: Granularity of the surrogate proportions assigned in the MCMC (i.e. num.slots)
#              Reciprocal of this value is the unit of the proportions, so e.g. for granularity
#              of 100, proportions are assigned in units of 1% (i.e. 1/100)
#              (default: 100)
# nsample:     Number of MCMC samples desired in output
#              Must be at least 1, and should generally be much larger than 1 (e.g. 100) for
#              a decent estimate of the posterior
#              This value determines num.iterations via the formula:
#              num.iterations = nsample * thin + burnin
#              (default: 100)
# burnin:      Number of MCMC iterations to discard from the start of the chain
#              It's usually a good idea to examine the profile of the MCMC to decide this value,
#              so it may be better to set this to 0 and then filter the output post-hoc based on
#              the profiles
#              (default: 50000, simply drawn from the example in the SOURCEFIND instructions PDF)
# thin:        Interval between sampled MCMC iterations after burn-in
#              Thinning like this can help mitigate autocorrelation in posterior draws, but the
#              degree of autocorrelation may not be known a priori, so it may be better to set
#              this to 1 and filter the output post-hoc based on the profiles
#              (default: 5000, simply drawn from the example in the SOURCEFIND instructions PDF)
BEGIN{
   OFS=": ";
   #Other parameters for the file:
   if (length(selfcopy) == 0) {
      selfcopy=1;
   } else if (selfcopy != 0 && selfcopy != 1) {
      print "Invalid selfcopy/self.copy.ind ("selfcopy") provided, must be either 0 or 1. Quitting." > "/dev/stderr";
      exit 5;
   };
   if (length(numsurr) == 0) {
      numsurr=2;
   } else if (numsurr <= 1) {
      print "Invalid numsurr/num.surrogates ("numsurr") provided, must be integer >= 2. Quitting." > "/dev/stderr";
      exit 5;
   };
   if (length(meansurr) == 0) {
      meansurr=2;
   } else if (meansurr <= 1) {
      print "Invalid meansurr/exp.num.surrogates ("meansurr") provided, must be greater than 1. Quitting." > "/dev/stderr";
      exit 5;
   };
   if (length(chunkfile) == 0) {
      print "No chunkfile specified, please specify one. Quitting." > "/dev/stderr";
      exit 2;
   };
   if (length(output) == 0) {
      print "Please specify an output file name for SOURCEFIND with the output variable. Quitting." > "/dev/stderr";
      exit 3;
   };
   if (length(granularity) == 0) {
      granularity=100;
   } else if (granularity <= 0) {
      print "Invalid granularity/num.slots ("granularity") provided, must be a positive integer. Quitting." > "/dev/stderr";
      exit 5;
   } else {
      granularity=int(granularity);
   };
   if (length(nsample) == 0) {
      nsample=100;
   } else if (nsample <= 1) {
      print "Invalid nsample ("nsample") provided, multiple MCMC samples are generally necessary. Quitting." > "/dev/stderr";
      exit 5;
   };
   if (length(burnin) == 0) {
      burnin=50000;
   } else if (burnin < 0) {
      print "Invalid burnin/num.burnin ("burnin") provided, must be at least 0, and positive burnin is generally recommended unless profiling the MCMC. Quitting." > "/dev/stderr";
      exit 5;
   };
   if (length(thin) == 0) {
      thin=5000;
   } else if (thin < 1) {
      print "Invalid thin/num.thin ("thin") provided, must be at least 1, and greater thin is generally recommended unless profiling the MCMC. Quitting." > "/dev/stderr";
      exit 5;
   };
   numiter=nsample*thin+burnin;
   if (meansurr > numsurr) {
      print "Expected mean number of surrogates ("meansurr") cannot exceed number of surrogates per iteration ("numsurr"). Quitting." > "/dev/stderr";
      exit 4;
   };
}
NR==1{
   idfile=FILENAME;
}
{
   if ($3 > 0) {
      pops[$2]+=1;
      if (pops[$2] == 1) {
         poplist=poplist" "$2;
      };
   };
}
END{
   poplist=substr(poplist, 2);
   print "self.copy.ind", selfcopy;
   print "num.surrogates", numsurr;
   print "exp.num.surrogates", meansurr;
   print "input.file.ids", idfile;
   print "input.file.copyvectors", chunkfile;
   print "save.file", output;
   print "copyvector.popnames", poplist;
   print "surrogate.popnames", poplist;
   print "target.popnames", poplist;
   print "num.slots", granularity;
   print "num.iterations", numiter;
   print "num.burnin", burnin;
   print "num.thin", thin;
}
