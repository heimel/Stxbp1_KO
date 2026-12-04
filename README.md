# Stxbp1_KO

MATLAB analysis and figure-generation scripts for the manuscript *Divisive normalization in mouse V1 is unchanged by increased thalamocortical short-term depression* by Cazemier et al.

## MATLAB dependency

The analysis requires [InVivoTools](https://github.com/heimel/InVivoTools). Add its top-level folder to your MATLAB path and run `load_invivotools` to load the toolbox.

## Generate the manuscript figures

- Run individual sections of [make_stxbp1_invivo_figures.m](make_stxbp1_invivo_figures.m) for the in vivo electrophysiology figures.
- Run individual sections of [make_stxbp1_slice_figures.m](make_stxbp1_slice_figures.m) for the slice electrophysiology figures.
- Run [make_explanation_figure_stdp_xos.m](make_explanation_figure_stdp_xos.m) for the schematic illustrating how short-term synaptic depression could contribute to cross-orientation suppression.
