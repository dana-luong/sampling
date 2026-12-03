## Per-subject convergence diagnostics for CHRR flux samples: Raftery-Lewis and Geweke on
## biomass, Geweke z and ESS across all reactions, and per-subject ACF, trace, ESS and Geweke plots.
## The across-model supplemental figure is made by plot_convergence.py.
##
## Usage: Rscript sampling_convergence.r [sample_dir] [id_file] [output_dir]
## Defaults: personalized recon2608 models, all subject IDs, <sample_dir>/convergence
library(coda)

args <- commandArgs(trailingOnly = TRUE)
base <- '/gs/gsfs0/users/dluong/ctx'
sample_dir <- if (length(args) >= 1) args[1] else file.path(base, 'samples/mesa/media_constrained_80/models_recon2608_atptmfix_ind')
id_file <- if (length(args) >= 2) args[2] else file.path(base, 'data/mesa/ids/all_subject_ids.txt')
output_dir <- if (length(args) >= 3) args[3] else file.path(sample_dir, 'convergence')
output_dir <- paste0(sub('/+$', '', output_dir), '/')
cat("Samples:", sample_dir, "\nSubject IDs:", id_file, "\nOutput:", output_dir, "\n")

# sns adds the ISE estimate of ESS (its "coda" method is coda::effectiveSize); data.table reads faster
has_sns <- requireNamespace('sns', quietly = TRUE)
has_dt <- requireNamespace('data.table', quietly = TRUE)
read_samples <- function(f) if (has_dt) data.table::fread(f, data.table = FALSE) else read.csv(f)

plot_ess_dis <- function(data, sample_id, output_dir, sample_file_prefix) {
  # Calculate effective sample size for each column
  ess_coda <- effectiveSize(as.matrix(data))
  # Save histogram of ESS (coda) to PNG
  pdf(paste0(output_dir, sample_file_prefix, sample_id, "_ess_coda_hist.pdf"), width = 8, height = 6)
  hist(ess_coda, main = paste("Histogram of ESS (coda method) for", sample_id), xlab = "ESS", col = "skyblue", breaks = 30)
  dev.off()
  # Save histogram of ESS (ise) to PNG
  if (has_sns) {
    ess_ise <- sns::ess(as.matrix(data), method = "ise")
    pdf(paste0(output_dir, sample_file_prefix, sample_id, "_ess_ise_hist.pdf"), width = 8, height = 6)
    hist(ess_ise, main = paste("Histogram of ESS (ise method) for", sample_id), xlab = "ESS", col = "salmon", breaks = 30)
    dev.off()
  }
}

plot_geweke_dis <- function(data, sample_id, output_dir, sample_file_prefix, SAVEPLOT) {
  gw_list <- numeric(ncol(data)) 
  for (i in seq_along(data)) {
    reaction_data <- data[[i]]
    rxn_mcmc <- as.mcmc(reaction_data)
    gw <- tryCatch(geweke.diag(rxn_mcmc, frac1 = 0.1, frac2 = 0.5)$z, 
                   error = function(e) NA) 
    gw_list[i] <- gw
  }
  
  # Count reactions with |z| > 1.96
  nonconverged_count <- sum(abs(gw_list) > 1.96, na.rm = TRUE)
  nonconverged_percent <- 100 * nonconverged_count / sum(!is.na(gw_list))
  
  if (SAVEPLOT) {
    pdf(paste0(output_dir, sample_file_prefix, sample_id, "_geweke_hist.pdf"), width = 8, height = 6)
    hist(gw_list, 
         main = paste("Histogram of Geweke z-scores for", sample_id), 
         xlab = "Geweke z-score", 
         col = "salmon", 
         breaks = 30,
         xlim = c(-4, 4))
    abline(v = c(-1.96, 1.96), col = "blue", lty = 2, lwd = 2)
    legend("topright", legend = c("|z| = 1.96"), col = "blue", lty = 2, lwd = 2)
    dev.off()
  }
  
  return(list(
    mean_geweke = mean(gw_list, na.rm = TRUE),
    median_geweke = median(gw_list, na.rm = TRUE),
    min_geweke = min(gw_list, na.rm = TRUE),
    max_geweke = max(gw_list, na.rm = TRUE),
    all_z = gw_list,
    n_nonconverged = nonconverged_count,
    pct_nonconverged = nonconverged_percent
  ))
}

plot_acf_trace <- function(MCMC, reaction, sample_id, output_dir, sample_file_prefix) {
  # Generate ACF autocorrelation plot
  # Interpretation: high auto-correlation at end of sampling period indicates non-convergence
  pdf(paste0(output_dir, sample_file_prefix, "acf_plot_", sample_id, ".pdf"), width = 8, height = 6)
  acf(MCMC,main = paste('ACF plot -', reaction, '-',sample_id))
  dev.off()
  
  # Generate trace plot
  # Interpretation: patterns in traceplot indicate non-convergence
  pdf(paste0(output_dir, sample_file_prefix, "trace_plot_", sample_id, ".pdf"), width = 8, height = 6)
  traceplot(MCMC,main = paste('Trace plot -', reaction, '-', sample_id))
  dev.off()
}

## Run Lewis Raftery, Geweke thresholds
run_diagnostics <- function(reaction, sample_ids, sample_dir, output_dir, sample_file_prefix, SAVEPLOT=FALSE) {
  
  results <- data.frame(
    sample_id = rep(NA_character_, length(sample_ids)),
    num_burn_in = rep(NA_real_, length(sample_ids)),
    sample_size = rep(NA_real_, length(sample_ids)),
    dependence_factor = rep(NA_real_, length(sample_ids)),
    biomass_geweke = rep(NA_real_, length(sample_ids)),
    # summarize Geweke z-scores across reactions per subject
    mean_geweke = rep(NA_real_, length(sample_ids)), 
    median_geweke = rep(NA_real_, length(sample_ids)),
    min_geweke = rep(NA_real_, length(sample_ids)),
    max_geweke = rep(NA_real_, length(sample_ids)),
    n_nonconverged = rep(NA_real_, length(sample_ids)),
    pct_nonconverged = rep(NA_real_, length(sample_ids))
  )
  
  for (s_ind in seq(sample_ids)) {
    sample_id <- sample_ids[s_ind]
    cat('Processing sample', sample_id, '\n')
    
    sample_file <- file.path(sample_dir, paste0(sample_file_prefix, sample_id, '_samples.csv'))
    print(sample_file)
    
    if (!file.exists(sample_file)) {
      warning(paste0(sample_file, ' does not exist'))
      next
    }
    
    data <- read_samples(sample_file)
    
    reaction_data <- data[[reaction]]
    MCMC = as.mcmc(reaction_data)
    
    # Calculate Raftery and Lewis diagnostic
    # Objective: how many samples are necessary to achieve accurate measurement?
    # Params:
    # q = quantile to estimate 
    # r = desired accuracy
    # s = probability of achieving accuracy
    # Outputs:
    # N = estimated number of samples needed for convergence
    # I = measure of autocorrelation (higher = non-convergence), should be < 5 https://search.r-project.org/CRAN/refmans/LaplacesDemon/html/Raftery.Diagnostic.html
    rl = raftery.diag(MCMC, q=0.025, r=0.005, s=0.95, converge.eps=0.001)
    results[s_ind, 'sample_id'] <- paste0(sample_file_prefix, sample_id)
    results[s_ind, 'num_burn_in'] <- rl$resmatrix[1]
    results[s_ind, 'sample_size'] <- rl$resmatrix[2]
    results[s_ind, 'dependence_factor'] <- rl$resmatrix[4]
    
    # Calculate Geweke diagnostic
    # Objective: Compare beginning and middle of sampling period
    # Output: z-score - |z|>1.96 indicates non-convergence
    gw <- geweke.diag(MCMC, frac1=0.1, frac2=0.5)
    results[s_ind, 'biomass_geweke'] <- abs(gw[[1]])
    
    if (SAVEPLOT) {
      plot_acf_trace(MCMC, reaction, sample_id, output_dir, sample_file_prefix)
      plot_ess_dis(data, sample_id, output_dir, sample_file_prefix)
    }
    
    geweke_result <- plot_geweke_dis(data, sample_id, output_dir, sample_file_prefix, SAVEPLOT = TRUE)
    results[s_ind, 'mean_geweke'] <- geweke_result$mean_geweke
    results[s_ind, 'median_geweke'] <- geweke_result$median_geweke
    results[s_ind, 'min_geweke'] <- geweke_result$min_geweke
    results[s_ind, 'max_geweke'] <- geweke_result$max_geweke
    results[s_ind, 'n_nonconverged'] <- geweke_result$n_nonconverged
    results[s_ind, 'pct_nonconverged'] <- geweke_result$pct_nonconverged
  }
  
  label <- if (sample_file_prefix == '') 'raw_' else sample_file_prefix
  write.csv(results, paste0(output_dir, label, 'conv_diagnostics.csv'), row.names = FALSE)
  
}


## Run convergence diagnostics

## Select reaction to assess convergence
reaction <- 'biomass_maintenance'
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

subject_ids <- readLines(id_file)
subject_ids <- subject_ids[nzchar(trimws(subject_ids))]

# Run RF and Geweke diagnostics: CFF-corrected samples for every subject, raw CHRR samples
# for the first subject as a check (written to cff_corrected_ and raw_conv_diagnostics.csv)
run_diagnostics(reaction, subject_ids, sample_dir, output_dir, 'cff_corrected_', TRUE)
run_diagnostics(reaction, subject_ids[1], sample_dir, output_dir, '')

if (length(warnings()) > 0) {
  print(warnings())
}

