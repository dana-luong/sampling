# Flux sampling
Scripts for running and analyzing flux sampling.

A typical workflow looks like:

(1) Generate samples and apply CFF correction:
- sample_ctx_and_cff_correct.mlx 
- submitJob_sample_and_cff_correct.sh

(2) Assess sampling convergence
- sampling_convergence.r
- subjectJob_sample_conv.sh

(3) Analyze samples 
- run DFA from model_comp/diff_flux_analysis.py 

