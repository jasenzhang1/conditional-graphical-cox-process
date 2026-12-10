# Data

The data analysis (Section 6) uses the in vivo spike-train recordings of
Zwang et al. (2025). They are archived on Zenodo and are not stored in this
repository.

## Getting the data

The seven files are archived on Zenodo as *Longitudinal Spike Train for
Conditional Graphical Modeling* (T. Zwang and A. Holbrook),
[doi:10.5281/zenodo.22924735](https://doi.org/10.5281/zenodo.22924735),
open access under the [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) license.

From the repository root, `make data` downloads them into this folder and skips
files already present. To download by hand instead, take them from the record
and place them directly in this folder (`data/`):

| File | Contents |
|---|---|
| `Tau1_t10_data.rda`, `Tau2_t10_data.rda`, `Tau3_t10_data.rda` | spike times of each tau-model mouse, split into 10-second windows; loads an object `LGCP_data` |
| `WT1_t10_data.rda`, `WT2_t10_data.rda`, `WT3_t10_data.rda` | the same for each wild-type mouse |
| `Brain_Region.RData` | brain region (hippocampus / entorhinal cortex) of every recorded neuron; loads `df_brain_region` |

`make analysis` checks that all seven files are present before it starts.

## What the pipeline does with them

`scripts_middle/1_preprocess_data/script_preprocess_mice_data.R` (functions in
`functions/00e_preprocessing.R`), for each mouse and stratum:

1. keeps the 10-second windows (replicates) of the stratum: VR on, and
   movement = 1 (running) or 0 (resting);
2. pre-selects the 75 most active neurons per region (hippocampus, entorhinal
   cortex) by total spike count over all windows of the dataset (every week,
   both movement states, VR on or off);
3. in each stratum separately, repeats until nothing changes:
   (a) drops a (window, neuron) replicate with fewer than 5 spikes, and
   (b) keeps the largest clique of neurons in which every pair shares at least
   one window, so that every pairwise intensity can be estimated (an exact
   maximum clique, `igraph::largest_cliques`; ties go to the clique with the
   most spikes);
4. keeps the neurons that are in the clique of both strata, so both strata use
   the same neurons;
5. keeps the top 50 neurons per region, ranked by spike count over VR-on
   windows of the two strata pooled (`region = "BOTH_100_NORMALIZED"`); a
   region with fewer than 50 neurons left after step 4 keeps them all;
6. writes `mice_data/week_only/<ID>_<stratum>_t10.RData`, the input to fitting.
