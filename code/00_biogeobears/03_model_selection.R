# =============================================================================
# 03_model_selection.R   Fit and compare the six BioGeoBEARS models (Table S4)
#   DEC, DIVA-like, BAYAREA-like, each with and without +J
#
# Usage (from the repository root):
#   Rscript code/00_biogeobears/03_model_selection.R <clade number 1-12> [cores]
# Output: rerun/model_selection/Clade<N>/Clade<N>_model_comparison.csv
# Published result: data/model_selection/Clade<N>_model_comparison.csv
#
# Run time: minutes for the small clades (1, 4, 6, 10-12), up to days for the large
# ones, because the number of possible ranges reaches 1,471 with 14 areas and
# at most 4 areas per range. Large clades also need a lot of memory.
# Based on the BioGeoBEARS example script by N. Matzke.
# =============================================================================
index <- as.integer(commandArgs(TRUE)[1]); stopifnot(index %in% 1:12)
if (!file.exists("code/00_functions.R")) stop("Set the working directory to the repository root first.")
ROOT <- normalizePath("."); dir.create("rerun/model_selection", recursive = TRUE, showWarnings = FALSE); setwd("rerun/model_selection")

# loads packages
library(rexpokit)
library(cladoRcpp)
library(BioGeoBEARS)
# if you don't have BioGeoBEARS, install it from github (you need Rtools and devtools installed):
# install_github(repo="nmatzke/BioGeoBEARS")
library(GenSA)
library(FD)
library(snow)
library(parallel)
library(phytools)
extdata_dir = np(system.file("extdata", package="BioGeoBEARS")) # BioGeoBEARS needs this
scriptdir = np(system.file("extdata/a_scripts", package="BioGeoBEARS"))


{
  # index <- 10
  # Input Files & Filenames -------------------------------------------------
  analysis_name <- paste0("Clade", index)
  output_dir <- paste0("Clade", index)
  out_name <- paste(output_dir, "/", analysis_name, sep="")
  dir.create(output_dir)
  sink(paste(out_name, "_logfile.txt", sep=""), append=FALSE, split=TRUE) 
  # Bufonidae (clade 3) was fitted with sparse matrices, which need the package
  # kexpmv (devtools::install_github("nmatzke/kexpmv")); all others with dense ones
  FORCE_SPARSE <- index == 3
  n_cores <- if (FORCE_SPARSE || length(commandArgs(TRUE)) < 2) 1 else as.integer(commandArgs(TRUE)[2])
  pdf_w <- 10 #dimensions for pdf output
  pdf_h <- 15
  
  # set this to FALSE to load results from previous runs, TRUE to run the analyses
  run_analysis = TRUE

  # 1=DEC 2=DIVA-like 3=BAYAREA-like 4=DEC+J 5=DIVA-like+J 6=BAYAREA-like+J
  MODELS_TO_RUN <- 1:6
  # models left out of MODELS_TO_RUN are read from this folder
  REUSE_DIR     <- paste0("Clade", index)
  # plots are not needed for the model comparison
  MAKE_PLOTS    <- FALSE
  timing_log    <- list()
  # use start_from_model to add new models (e.g. add a 4th model to a script that had only 3 models), run only new models and re-run model comparison
  # warning: this will set run_analysis to TRUE after the (start_model)th model, so
  # if start_model is set to e.g. 1, it WILL re-run all models starting from model 1
  # so if you only want to re-load previous models, better comment this line...
  start_from_model = FALSE
  
  # define the names of each of the models you intend to run. You have to set them in the script below	
  # these will be the names of output files (plots, result objects, etc)
  filename_vector <- c(
    paste(out_name, "DEC", sep=""), # model 1
    paste(out_name, "DIVA-like", sep=""), # model 2
    paste(out_name, "BAYAREA-like", sep=""), # model 3... etc
    paste(out_name, "DEC+J", sep=""), 
    paste(out_name, "DIVA-like+J", sep=""), 
    paste(out_name, "BAYAREA-like+J", sep="")
  )
  
  # creates a vector to store the inputs for the analysis and their names
  number_analyses <- length(filename_vector) # the number of models you intend to set
  BGB_inputs <- vector(mode = "list", length = number_analyses)
  names(BGB_inputs) <- filename_vector
  
  # reads distributions, give in Phylip format [first row: Ntaxa Nareas (A B C...)]
  # other rows:
  # SpeciesA 100
  # SpeciesB 010
  # SpeciesC 011
  geogfn =  file.path(ROOT, "data/phylogeny_ranges", paste0("Clade", index, "_geo.txt"))
  tipranges = getranges_from_LagrangePHYLIP(geogfn)
  # gets the species names from the distribution file
  # species without range data will be dropped from the input tree later, so check carefully
  species <- rownames(tipranges@df)
  
  # reads tree - needs to be fully resolved, have no very short branches
  # ages should be in millions of years, values between 0 and 1000
  # preferrably a 'target' tree -- consensus or maximum clade credibility
  # trfn = tree file name. BioGeoBEARS needs the complete path
  #reads the tree, prunes terminals to keep only species with geographical data, saves a copy
  unpruned_tree <- file.path(ROOT, "data/phylogeny_ranges", paste0("Clade", index, ".tre"))
  unpruned_tree <- read.tree(unpruned_tree)
  pruned_tree <- ladderize(keep.tip(unpruned_tree, tip = species),right=TRUE)
  trfn <-  paste(out_name,"pruned_input_tree.nwk", sep= "")
  write.tree(pruned_tree, file = trfn)
  tr <- read.tree(trfn)
  plot(tr) # let's plot it just because we love cladograms
  axisPhylo() # especially if they are dated!
  
  # number of areas and max number of areas a species can occur
  numareas <- length(tipranges@df[1,])
  # defines max range size as the one observed in the tips
  # you can set max_range_size manually to a value higher than max_observed_range_size (but not lower)
  max_observed_range_size <- max(rowSums(dfnums_to_numeric(tipranges@df)))
  
  
  max_range_size <- max_observed_range_size
  
  # the total number of possible ranges depends both on the number of areas and max number of areas a species can occupy
  # if it is higher than ~600, the matrix to be exponentiated is too big and calculations will freeze:
  numstates_from_numareas(numareas=numareas, maxareas=max_range_size, include_null_range=TRUE)
  
  #this will make model testing easier later by adjusting the size of the table and collecting the names and results
  analysis_count <- 1
  model_count <- 1
  model_names <- vector(mode = "list", length = 0)
  all_analyses <- vector(mode = "list", length = 0)
  
  
  # Set Up Models -----------------------------------------------------------
  
  # below, define the parameters and inputs for each of the models you want to test
  # modify the code below for your own purposes	
  
  
  ## BioGeoBEARS object ------------------------------------------------------
  
  # defines a BioGeoBEARS object, inputs trees and ranges, sets various parameters for the program
  # these parameters will be used for downstream models
  # other models will be constructed as modifications of this object
  BioGeoBEARS_run_object_DEC = define_BioGeoBEARS_run() # Initialize a default model
  BioGeoBEARS_run_object_DEC$trfn = trfn # Give BioGeoBEARS the location of the phylogeny Newick file
  BioGeoBEARS_run_object_DEC$geogfn = geogfn # Give BioGeoBEARS the location of the geography text file
  BioGeoBEARS_run_object_DEC$max_range_size = max_range_size # Input the maximum range size
  BioGeoBEARS_run_object_DEC$min_branchlength = 0.000001 # Min to treat tip as a direct ancestor (no speciation event)
  BioGeoBEARS_run_object_DEC$include_null_range = TRUE # set to FALSE for e.g. DEC* model, DEC*+J, etc.
  BioGeoBEARS_run_object_DEC$on_NaN_error = -1e50 # returns very low lnL if parameters produce NaN error (underflow check)
  BioGeoBEARS_run_object_DEC$speedup = TRUE          # shorcuts to speed ML search; use FALSE if worried (e.g. >3 params)
  BioGeoBEARS_run_object_DEC$use_optimx = TRUE    # if FALSE, use optim() instead of optimx()
  BioGeoBEARS_run_object_DEC$num_cores_to_use <- n_cores # use more cores to speed it up; this requires library(parallel) and/or library(snow)
  BioGeoBEARS_run_object_DEC$force_sparse = FORCE_SPARSE
  BioGeoBEARS_run_object_DEC$return_condlikes_table = TRUE # Good default settings to get ancestral states
  BioGeoBEARS_run_object_DEC$calc_TTL_loglike_from_condlikes_table = TRUE # Good default settings to get ancestral states
  BioGeoBEARS_run_object_DEC$calc_ancprobs = TRUE    # get ancestral states from optim run
  
  
  # Unconstrained Analysis  --------------------------------------------------
  
  ## DEC model ---------------------------------------------------------------
  
  # this is identical to Lagrange's original Dispersal-Extinction-Cladogenesis model
  
  # the object set above runs the DEC model by default, so just store the run object in the BGB_inputs vector
  BGB_inputs[[model_count]] <- BioGeoBEARS_run_object_DEC
  filename_vector[[model_count]]
  check_BioGeoBEARS_run(BGB_inputs[[model_count]]) # checks the object and parameters
  model_count <- model_count+1
  
  
  ## DIVALIKE model ----------------------------------------------------------
  
  # this is a modified version of Dispersal-Extinction-Cladogenesis model, but with DIVA's inheritance mode at cladogenetic events
  
  #copies the run object of DEC and only modifies relevant parameters
  BioGeoBEARS_run_object_DVL = BioGeoBEARS_run_object_DEC
  
  # Set up DIVALIKE model
  # Remove subset-sympatry
  BioGeoBEARS_run_object_DVL$BioGeoBEARS_model_object@params_table["s","type"] = "fixed"
  BioGeoBEARS_run_object_DVL$BioGeoBEARS_model_object@params_table["s","init"] = 0.0
  BioGeoBEARS_run_object_DVL$BioGeoBEARS_model_object@params_table["s","est"] = 0.0
  BioGeoBEARS_run_object_DVL$BioGeoBEARS_model_object@params_table["ysv","type"] = "2-j"
  BioGeoBEARS_run_object_DVL$BioGeoBEARS_model_object@params_table["ys","type"] = "ysv*1/2"
  BioGeoBEARS_run_object_DVL$BioGeoBEARS_model_object@params_table["y","type"] = "ysv*1/2"
  BioGeoBEARS_run_object_DVL$BioGeoBEARS_model_object@params_table["v","type"] = "ysv*1/2"
  # Allow classic, widespread vicariance; all events equiprobable
  BioGeoBEARS_run_object_DVL$BioGeoBEARS_model_object@params_table["mx01v","type"] = "fixed"
  BioGeoBEARS_run_object_DVL$BioGeoBEARS_model_object@params_table["mx01v","init"] = 0.5
  BioGeoBEARS_run_object_DVL$BioGeoBEARS_model_object@params_table["mx01v","est"] = 0.5
  
  # store the run object in the BGB_inputs vector
  BGB_inputs[[model_count]] <- BioGeoBEARS_run_object_DVL
  filename_vector[[model_count]]
  check_BioGeoBEARS_run(BGB_inputs[[model_count]]) # checks the object and parameters
  model_count <- model_count+1
  
  
  ## BAYAREALIKE model -------------------------------------------------------
  
  # this is a modified version of Dispersal-Extinction-Cladogenesis model, but with descendants inheriting exactly the same range as the ancestors
  
  # copies the run object of DEC and only modifies relevant parameters
  BioGeoBEARS_run_object_BAL = BioGeoBEARS_run_object_DEC
  
  # Set up BAYAREALIKE model
  # No subset sympatry
  BioGeoBEARS_run_object_BAL$BioGeoBEARS_model_object@params_table["s","type"] = "fixed"
  BioGeoBEARS_run_object_BAL$BioGeoBEARS_model_object@params_table["s","init"] = 0.0
  BioGeoBEARS_run_object_BAL$BioGeoBEARS_model_object@params_table["s","est"] = 0.0
  # No vicariance
  BioGeoBEARS_run_object_BAL$BioGeoBEARS_model_object@params_table["v","type"] = "fixed"
  BioGeoBEARS_run_object_BAL$BioGeoBEARS_model_object@params_table["v","init"] = 0.0
  BioGeoBEARS_run_object_BAL$BioGeoBEARS_model_object@params_table["v","est"] = 0.0
  # Adjust linkage between parameters
  BioGeoBEARS_run_object_BAL$BioGeoBEARS_model_object@params_table["ysv","type"] = "1-j"
  BioGeoBEARS_run_object_BAL$BioGeoBEARS_model_object@params_table["ys","type"] = "ysv*1/1"
  BioGeoBEARS_run_object_BAL$BioGeoBEARS_model_object@params_table["y","type"] = "1-j"
  # Only sympatric/range-copying (y) events allowed, and with exact copying (both descendants always the same size as the ancestor)
  BioGeoBEARS_run_object_BAL$BioGeoBEARS_model_object@params_table["mx01y","type"] = "fixed"
  BioGeoBEARS_run_object_BAL$BioGeoBEARS_model_object@params_table["mx01y","init"] = 0.9999
  BioGeoBEARS_run_object_BAL$BioGeoBEARS_model_object@params_table["mx01y","est"] = 0.9999
  
  # store the run object in the BGB_inputs vector
  BGB_inputs[[model_count]] <- BioGeoBEARS_run_object_BAL
  filename_vector[[model_count]]
  check_BioGeoBEARS_run(BGB_inputs[[model_count]]) # checks the object and parameters
  model_count <- model_count+1
  
  
  ## MODELS WITH FOUNDER-EVENT SPECIATION ------------------------------------
  
  # beware of overfitting!! see Ree & SanMartín 2018: https://doi.org/10.1111/jbi.13173
  # copies the run objects above and adds jump dispersal (founder-event speciation)
  
  ### DEC+J
  BioGeoBEARS_run_object_DECJ <- BioGeoBEARS_run_object_DEC
  BioGeoBEARS_run_object_DECJ$BioGeoBEARS_model_object@params_table["j","type"] = "free"
  BioGeoBEARS_run_object_DECJ$BioGeoBEARS_model_object@params_table["j","init"] = 0.0001
  BioGeoBEARS_run_object_DECJ$BioGeoBEARS_model_object@params_table["j","est"] = 0.0001
  
  # store the run object in the BGB_inputs vector
  BGB_inputs[[model_count]] <- BioGeoBEARS_run_object_DECJ
  filename_vector[[model_count]]
  check_BioGeoBEARS_run(BGB_inputs[[model_count]]) # checks the object and parameters
  model_count <- model_count+1
  
  ### DIVALIKE+J
  BioGeoBEARS_run_object_DVLJ <- BioGeoBEARS_run_object_DVL
  BioGeoBEARS_run_object_DVLJ$BioGeoBEARS_model_object@params_table["j","type"] = "free"
  BioGeoBEARS_run_object_DVLJ$BioGeoBEARS_model_object@params_table["j","init"] = 0.0001
  BioGeoBEARS_run_object_DVLJ$BioGeoBEARS_model_object@params_table["j","est"] = 0.0001
  # Under DIVALIKE+J, the max of "j" should be 2, not 3 (as is default in DEC+J)
  BioGeoBEARS_run_object_DVLJ$BioGeoBEARS_model_object@params_table["j","min"] = 0.00001
  BioGeoBEARS_run_object_DVLJ$BioGeoBEARS_model_object@params_table["j","max"] = 1.99999
  
  # store the run object in the BGB_inputs vector
  BGB_inputs[[model_count]] <- BioGeoBEARS_run_object_DVLJ
  filename_vector[[model_count]]
  check_BioGeoBEARS_run(BGB_inputs[[model_count]]) # checks the object and parameters
  model_count <- model_count+1	
  
  ### BAYAREALIKE+J
  BioGeoBEARS_run_object_BALJ <- BioGeoBEARS_run_object_BAL
  BioGeoBEARS_run_object_BALJ$BioGeoBEARS_model_object@params_table["j","type"] = "free"
  BioGeoBEARS_run_object_BALJ$BioGeoBEARS_model_object@params_table["j","init"] = 0.0001
  BioGeoBEARS_run_object_BALJ$BioGeoBEARS_model_object@params_table["j","est"] = 0.0001
  # Under BAYAREALIKE+J, the max of "j" should be 1, not 3 (as is default in DEC+J) or 2 (as in DIVALIKE+J)
  BioGeoBEARS_run_object_BALJ$BioGeoBEARS_model_object@params_table["j","min"] = 0.00001
  BioGeoBEARS_run_object_BALJ$BioGeoBEARS_model_object@params_table["j","max"] = 0.99999
  
  # store the run object in the BGB_inputs vector
  BGB_inputs[[model_count]] <- BioGeoBEARS_run_object_BALJ
  filename_vector[[model_count]]
  check_BioGeoBEARS_run(BGB_inputs[[model_count]]) # checks the object and parameters
  model_count <- model_count+1
  
  
  ## TIME-STRATIFIED + DISPERSAL MATRICES ANALYSES ---------------------------
  
  #template modifiers — leave this here for reference
  # BioGeoBEARS_run_object$dispersal_multipliers_fn = "dispersal_matrix.txt"
  # BioGeoBEARS_run_object$areas_allowed_fn = "areas_allowed.txt"
  # BioGeoBEARS_run_object$areas_adjacency_fn = "areas_adjacency.txt"
  # BioGeoBEARS_run_object$distsfn = "distances_matrix.txt"
  # BioGeoBEARS_run_object$dispersal_multipliers_fn = "dispersalmatrix.txt"
  # BioGeoBEARS_run_object$timesfn = "timeperiods.txt"
  
  
  # RUNS ALL MODELS ---------------------------------------------------------
  
  # just in case, let's re-check that the BGB objects are in good shape:
  lapply(BGB_inputs, check_BioGeoBEARS_run)
  
  # for each of the inputs stored in BGB_inputs,
  # runs analyses or loads previous results
  
  # by default this runs all analysis stored in BGB_inputs
  # change the value of run_how_many_analyses if you want to run just the first e.g. 3 models
  run_how_many_analyses = length(BGB_inputs)
  
  while (!is.null(dev.list())) {dev.off()} #clear the plotting space
  for (i in 1:run_how_many_analyses){
    if(check_BioGeoBEARS_run(BGB_inputs[[i]])){ #skips the analysis if the BGB object is not good to go
      filename = filename_vector[[i]] #gets the name for the output files
      if (i==start_from_model) {run_analysis=TRUE} # by default it starts from model 1 (e.g. runs all the models). Change start_from_model if you have added more models later and want to run model comparison between them and the ones you had already run
      if (run_analysis && (i %in% MODELS_TO_RUN)) { #runs analysis...
        cat("\n\n===== model ", i, " / ", run_how_many_analyses, "  ", basename(filename),
            "  start ", format(Sys.time()), " =====\n\n", sep="")
        t0 <- Sys.time()
        BGB_res = bears_optim_run(BGB_inputs[[i]])
        t1 <- Sys.time()
        timing_log[[basename(filename)]] <- as.numeric(difftime(t1, t0, units="mins"))
        cat("\n===== model ", i, " took ", round(timing_log[[basename(filename)]], 2),
            " min, LnL = ", get_LnL_from_BioGeoBEARS_results_object(BGB_res), " =====\n\n", sep="")
        save(BGB_res, file=paste(filename,".Rdata", sep =""))
        if (MAKE_PLOTS) {
        pdf(paste(filename,"_pie.pdf", sep =""), width=pdf_w, height=pdf_h)
        plot_BioGeoBEARS_results(BGB_res, filename, addl_params=list("j"), plotwhat="pie", label.offset=0.45, tipcex=0.7, statecex=0.7, splitcex=0.6, titlecex=0.8, plotsplits=TRUE, cornercoords_loc=scriptdir, include_null_range=TRUE, tr=tr, tipranges=tipranges)
        while (!is.null(dev.list())) {dev.off()}
        pdf(paste(filename,"_text.pdf", sep =""), width=pdf_w, height=pdf_h)
        plot_BioGeoBEARS_results(BGB_res, filename, addl_params=list("j"), plotwhat="text", label.offset=0.45, tipcex=0.7, statecex=0.7, splitcex=0.6, titlecex=0.8, plotsplits=TRUE, cornercoords_loc=scriptdir, include_null_range=TRUE, tr=tr, tipranges=tipranges)
        while (!is.null(dev.list())) {dev.off()}
        jpeg(paste(filename,"_pie.jpg", sep =""), w= pdf_w*100, h= pdf_h*100, pointsize = 18, quality = 90)
        plot_BioGeoBEARS_results(BGB_res, filename, addl_params=list("j"), plotwhat="pie", label.offset=0.45, tipcex=0.7, statecex=0.7, splitcex=0.6, titlecex=0.8, plotsplits=TRUE, cornercoords_loc=scriptdir, include_null_range=TRUE, tr=tr, tipranges=tipranges)
        while (!is.null(dev.list())) {dev.off()}
        } # END if (MAKE_PLOTS)
      } else { #or loads results.
        reuse_fn <- file.path(REUSE_DIR, paste0(basename(filename), ".Rdata"))
        if (!file.exists(reuse_fn)) { stop(paste0("cannot find previous result: ", reuse_fn)) }
        cat("\nmodel ", i, " not re-run, loading ", reuse_fn, "\n", sep="")
        load(reuse_fn)
      }
      
      model_names[[analysis_count]] <- filename
      all_analyses[[analysis_count]] <- BGB_res
      analysis_count <- analysis_count+1
    }
  }
  
  
  # TESTS MODEL FIT WITH AIC ------------------------------------------------
  
  # set up empty tables to store the statistical results
  n_models <- length(all_analyses)
  n_taxa = length(tr$tip.label)
  model_comparison <- matrix(NA, ncol = 6, nrow = n_models)
  rownames(model_comparison) <-  model_names
  colnames(model_comparison) <-  c("LnL", "k", "AICc", "AICw", "d", "e")
  
  # defines a function to collect relevant results from the output of BioGeoBEARS	
  fetch_BGB_results <- function(BioGeoBEARS_result_object, n_taxa) {
    # gets log-likelihood of the data given this model
    LnL <- get_LnL_from_BioGeoBEARS_results_object(BioGeoBEARS_result_object)
    #gets number of free parameters the model
    n_parameters <- sum(BioGeoBEARS_result_object$inputs$BioGeoBEARS_model_object@params_table[,1]=="free")
    # calculates AICc
    aicc <- (-2*LnL)+((2*n_parameters)+(((2*n_parameters)*(n_parameters+1))/(n_taxa-n_parameters-1)))
    # gets estimated rates of dispersal and extinction
    dispersal <- BioGeoBEARS_result_object$outputs@params_table["d","est"]
    extinction <- BioGeoBEARS_result_object$outputs@params_table["e","est"]
    return(c(LnL, n_parameters, aicc, dispersal, extinction))
  }
  
  # apply the above function to extract results from all models, and organize results in a table
  aic_models <- sapply(all_analyses,fetch_BGB_results, n_taxa = n_taxa)
  model_comparison[,1] <- aic_models[1,]
  model_comparison[,2] <- aic_models[2,]
  model_comparison[,3] <- aic_models[3,]
  model_comparison[,4] <- aic.w(aic_models[3,])
  model_comparison[,5] <- aic_models[4,]
  model_comparison[,6] <- aic_models[5,]
  
  # outputs table with model comparison
  model_comparison
  write.csv(model_comparison, paste(out_name, "_model_comparison.csv", sep=""))
  
  # per-model timing
  cat("\n\n===== minutes per model =====\n")
  print(unlist(timing_log))

  # saves all inputs and all outputs
  save(BGB_inputs, file=paste(out_name, "_all_inputs.Rdata", sep =""))
  save(all_analyses, file=paste(out_name, "_all_results.Rdata", sep =""))
  
  # Finished
  sink(file = NULL)
}


