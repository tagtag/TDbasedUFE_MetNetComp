
# Validating MetNetComp against a single-deletion metabolome

Code for *What Single-Deletion Metabolomics Can and Cannot Validate in a
Growth-Coupling Gene-Deletion Database*. It tests
[MetNetComp](https://metnetcomp.github.io/database1/indexFiles/index.html), a
database of minimal gene-deletion strategies for growth-coupled production,
against the single-gene-deletion metabolome of *Escherichia coli* measured by
Fuhrer et al. (2017), using tensor-decomposition-based unsupervised feature
extraction.

The preprint is [arXiv:2612.40985](https://arxiv.org/abs/2612.40985)
(doi:[10.48550/arXiv.2612.40985](https://doi.org/10.48550/arXiv.2612.40985)),
where the supplementary material is an ancillary file. The paper is under
review at IEEE Transactions on Computational Biology and Bioinformatics
(TCBB-2026-12-1270).

**Everything rests on public data.** Acquisition, analysis and figures all run
again on another machine.

> The comments inside the scripts, the messages they print and the files under
> `notes/` are in Japanese. This README, the figures and every result file are
> in English.

---

## Getting the data

Four public resources are used. `00_download.R` fetches all of them and
verifies the counts.

| Resource | Contents | Source |
| --- | --- | --- |
| EBI BioStudies S-BSST5 | Metabolome of the *E. coli* Keio single-deletion collection. Raw intensities 540 MB, z-scores 215 MB | Fuhrer T, Zampieri M, Sevin DC, Sauer U, Zamboni N (2017) *Mol Syst Biol* 13:907 |
| MetNetComp | 26,792 minimal gene-deletion strategies over 443 targets for iML1515, and the alternative genes | Tamura T (2023) *IEEE/ACM TCBB* 20(6):3748-3758 |
| BiGG | The iML1515 model: GPR rules and subsystem annotation | King ZA et al. (2016) *Nucleic Acids Res* 44:D515-D522 |
| PRECISE-1K | Gene annotation table `gene_info.csv`, mapping b numbers to gene names and synonyms | Lamoureux CR et al. (2023) *Nucleic Acids Res* 51(19):10176-10193 — [SBRG/precise1k](https://github.com/SBRG/precise1k) (MIT) |

The downloaded data are not kept in the repository (see `.gitignore`);
`00_download.R` fetches them again.

```
Rscript 00_download.R
```

The first run takes about 15 minutes: 540 MB to download and 443 pages to
visit. Later runs skip what is already there and finish in seconds.

### One trap in the acquisition

The links on the MetNetComp index pages carry the HTML entity `&amp;`.
Applying a regular expression without resolving the entity first produces the
malformed key `&_c` and silently drops the 78 strategies whose target is
`amp_c`. `00_download.R` resolves entities first and asserts the resulting
counts (26,792 strategies, 443 targets, 78 for `amp_c`).

---

## Reproducing the analysis

```
Rscript run_all.R list        list the scripts that would run, and stop
Rscript run_all.R figures     redraw the figures from the existing csv (minutes)
Rscript run_all.R analysis    run the analysis, given hosvd.rds (about an hour)
Rscript run_all.R             everything from the download on (hours)
```

The run stops at the first script that fails and prints the tail of its log.
Each script writes to `logs/<name>_<timestamp>.log`.

### Environment

The analysis has been run in the following environment; see also
`logs/sessionInfo.txt`.

- R 4.2.0
- `data.table` 1.14.2, `jsonlite` 2.0.0, `readxl` 1.4.3
- Building and decomposing the tensor needs about 32 GB of memory
- The download step needs a host with network access

`pbs/` holds the job scripts for the cluster of the Institute for Chemical
Research, Kyoto University. They are not needed to reproduce anything: every
script runs under plain `Rscript`.

---
## The scripts

Last updated: 2026-12-26

### Acquiring the data

- **`00_download.R`** — Downloads every public data set the reproduction needs
  - Outputs: `metnetcomp/iML1515_all_minimal_strategies.csv`
  - Log: `logs/00_download_20261130_150542_5968728.log`
- **`get_raw.R`** — Fetches the raw intensity files; run where the network is reachable
- **`download_fuhrer_metnetcomp.R`** — Fuhrer et al. 2017 metabolome against MetNetComp strategies
- **`check_raw_labels.R`** — Inspects the sample labels of the raw files

### Building and decomposing the tensor

- **`build_raw_tensor.R`** — Stores the raw intensities for the tensor without collapsing
  - Outputs: `fuhrer_raw_pos.rds`, `fuhrer_raw_neg.rds`, `fuhrer_tensor_index.rds`
- **`build_tensor.R`** — Assembles the tensor from the raw intensities, untransformed
  - Outputs: `tensor_pos.rds`, `tensor_neg.rds`
- **`assemble_tensor.R`** — Concatenates positive and negative ions into the tensor to decompose
  - Outputs: `tensor_all.rds`
- **`hosvd.R`** — Higher-order singular value decomposition
  - Outputs: `hosvd_mode1.rds`, `hosvd_mode3.rds`, `hosvd.rds`

### Properties of the data

- **`replicate_structure.R`** — Whether the four replicates are exchangeable or 2x2
  - Log: `logs/replicate_structure_20261203_164757_5973430.log`
- **`pair_origin.R`** — What separates replicates 1,2 from replicates 3,4
  - Log: `logs/pair_origin_20261130_151931.log`
- **`ion_quality.R`** — Reliability of every ion
  - Log: `logs/ion_quality_20261130_151943.log`
- **`choose_transform.R`** — Chooses the transform from the data
  - Log: `logs/choose_transform_20261130_151954.log`
- **`variance_components.R`** — Variance components per ion: strain, pair, within pair
- **`ion_side_resolution.R`** — Whether the ion-side sets can distinguish subsystems at all
- **`resolution_vs_rank.R`** — Whether the lack of specificity is biology or measurement resolution

### Demanding reproduction of the predicted outcome

- **`check_and_first_test.R`** — Self-contained version of the first test
- **`analysis_main.R`** — MetNetComp predictions against the Fuhrer 2017 metabolome
- **`analysis_main2.R`** — Revised version of analysis_main.R
- **`analysis_block.R`** — Block-preserving shuffle and aggregation by target
- **`analysis_exact.R`** — Target-level test against an exact null
- **`analysis_controls.R`** — Checks on possible confounders
- **`analysis_cluster_calibrated.R`** — Calibrated cluster-level test
- **`analysis_final.R`** — Final version of the strong-demand test
  - Log: `logs/analysis_final_20261130_152028.log`
- **`metabolite_direct.R`** — Reads the metabolite side directly
  - Outputs: `metabolite_direct.csv`, `tensor_all.rds`
- **`auc_validation.R`** — Repeats the analysis with an effect size (AUC)
  - Outputs: `auc_validation.csv`

### Coherence

- **`strategy_enrichment.R`** — First attempt: whether the genes of a strategy align on the strain-mode vectors
  - Outputs: `strategy_enrichment.csv`
- **`strategy_enrichment2.R`** — First attempt, revised: corrects the null population
  - Outputs: `strategy_enrichment2.csv`
- **`strategy_enrichment3.R`** — First attempt, final: top 20 strain-mode ranks, nested sets collapsed
  - Outputs: `strategy_enrichment3.csv`
- **`coherence_same_ground.R`** — Measures pathways and strategies on the same footing
  - Outputs: `coherence_same_ground.csv`
  - Log: `logs/coherence_same_ground_20261130_152415.log`
- **`pool_control.R`** — Whether the coherence is a property of the strategies or of the pool
  - Outputs: `pool_control.csv`
  - Log: `logs/pool_control_20261130_152433.log`
- **`connectivity_control.R`** — Caveat 3: coherence from being strategies, or from being connected
  - Outputs: `connectivity_control.csv`
  - Log: `logs/connectivity_control_20261130_152454.log`
- **`norm_matched.R`** — Whether coherence follows from selecting genes of large effect
  - Outputs: `norm_matched.csv`
  - Log: `logs/norm_matched_20261203_134814_5973143.log`
- **`rank_sweep.R`** — Does the decomposition do work: a sweep over the ion-mode rank
  - Outputs: `rank_sweep.csv`
  - Log: `logs/rank_sweep_20261130_152712.log`
- **`caveats_1_2.R`** — Caveat 1 (multiplicity) and caveat 2 (reversal in small strategies)
  - Outputs: `caveats_1_2.csv`
- **`caveat_1_revised.R`** — Reworking of caveat 1, with the dependence on set size quantified
  - Outputs: `caveat_1_revised.csv`
  - Log: `logs/caveat_1_revised_20261130_152753.log`
- **`recheck_cyto.R`** — Whether the result holds under the declared design
  - Outputs: `recheck_cyto.csv`
  - Log: `logs/recheck_cyto_20261130_152807.log`
- **`core_vs_specific.R`** — Whether the coherence of a strategy reduces to that of the core
  - Outputs: `core_vs_specific.csv`
  - Log: `logs/core_vs_specific_20261130_152832.log`
- **`core_genes.R`** — Identifies the repertoire of genes used again and again
  - Outputs: `core_genes.csv`
  - Log: `logs/core_genes_20261130_152823.log`
- **`subsystem_validation.R`** — Whether subsystem enrichment matches the subsystem itself
- **`what_moves.R`** — What actually moves when the genes of a pathway are deleted
  - Outputs: `what_moves.csv`

### Identifying the components

- **`component_readout.R`** — Reads out the components and fixes the signed/absolute mismatch
  - Outputs: `component_readout.txt`, `strategy_abs.csv`
- **`component_readout2.R`** — Which ions lead each component
  - Outputs: `component_readout2.csv`
- **`component_sanity.R`** — Checks that the decomposition itself works
  - Outputs: `component_sanity.csv`
- **`component_2_3.R`** — What components 2 and 3 are
  - Outputs: `component_2_3_ions.csv`, `component_2_3_strains.csv`, `component_2_3_sets.csv`
  - Log: `logs/component_2_3_20261130_152857.log`

### Where the targets lie

- **`interaction_test.R`** — Whether a strategy carries information about its own target
  - Outputs: `interaction_test.csv`
  - Log: `logs/interaction_test_20261204_001110.log`
- **`angles.R`** — Where the targets lie in the low-dimensional representation
  - Outputs: `angles.csv`
  - Log: `logs/angles_20261204_001043.log`
- **`controllability.R`** — Whether controllability of a target meets its main effect in the data
  - Outputs: `controllability.csv`
  - Log: `logs/controllability_test_20261204_001419.log`
- **`controllability_angle.R`** — Measures controllability as an angle instead
  - Outputs: `controllability_angle.csv`
  - Log: `logs/controllability_angle_20261204_001058.log`
- **`controllability_test.R`** — Controllability: one test fixed in advance
  - Outputs: `controllability_test.csv`
  - Log: `logs/controllability_test_20261204_001419.log`
- **`points_table.R`** — From the metabolites of iML1515 to the points used in the angle tests
  - Outputs: `points_table.csv`
  - Log: `logs/points_table_20261204_090024.log`
- **`points_chem.R`** — Whether target and non-target points differ in the properties of their ions
  - Outputs: `points_chem.csv`
  - Log: `logs/points_chem_20261204_102346.log`
- **`search_value.R`** — Whether coherence can guide a search for strategies
  - Outputs: `search_value_screen.csv`, `search_value_greedy.csv`
  - Log: `logs/search_value_20261217_094322_5991979.log`
- **`subset_decoys.R`** — Whether coherence separates a minimal strategy from its own subsets
  - Outputs: `subset_decoys_pairs.csv`, `subset_decoys_screen.csv`
  - Log: `logs/subset_decoys_20261217_141610_5992403.log`
- **`subset_ceiling.R`** — Whether the drop from parent to subset is a ceiling effect
  - Outputs: `subset_ceiling.csv`
  - Log: `logs/subset_ceiling_20261217_142444_5992410.log`
- **`consume_hypothesis.R`** — Whether the targets that work are those whose consuming enzyme is deleted
  - Outputs: `consume_hypothesis.csv`
  - Log: `logs/consume_hypothesis_20261019_155439_5194184.log`
- **`target_direction.R`** — Whether the target compound lies along the direction a strategy points
  - Outputs: `target_direction.csv`
  - Log: `logs/target_direction_20261019_153410_5194161.log`
- **`target_shortlist.R`** — Candidate targets, strategy by strategy
  - Outputs: `target_shortlist.csv`, `target_shortlist_top.csv`
  - Log: `logs/target_shortlist_20261019_154607_5194173.log`

### Alternative genes, complexes and isozymes

- **`isozyme_census.R`** — Isozymes in iML1515 and an upper bound on the expansion factor
  - Outputs: `isozyme_census_reactions.csv`, `isozyme_census_genes.csv`, `isozyme_census_strategies.csv`
  - Log: `logs/isozyme_census_20261130_152956.log`
- **`fetch_alternatives.R`** — Fetches the alternative genes and fixes the expansion factor
  - Outputs: `alternatives.csv`, `expansion.csv`
  - Log: `logs/fetch_alternatives_20261130_153002.log`
- **`verify_alt_semantics.R`** — Whether MetNetComp's alternativeGenes are AND groups or OR groups
  - Outputs: `alt_semantics.csv`
  - Log: `logs/verify_alt_semantics_20261130_153013.log`
- **`core_as_complex.R`** — Whether the core genes are complex representatives
  - Outputs: `core_as_complex.csv`
  - Log: `logs/core_as_complex_20261130_153017.log`
- **`swap_representative.R`** — Whether the result depends on which representative is listed
  - Outputs: `swap_representative.csv`
  - Log: `logs/swap_representative_20261130_153022.log`
- **`swap_by_gene.R`** — Which subunit the drop on swapping the representative is due to
  - Outputs: `swap_by_gene.csv`
  - Log: `logs/swap_by_gene_20261130_153059.log`
- **`core_isozymes.R`** — Whether isozymes are among the thirteen core genes
  - Outputs: `core_isozymes.csv`
  - Log: `logs/core_isozymes_20261130_153112.log`
- **`collapse_isozymes.R`** — Whether strategies stay coherent once isozymes are collapsed
  - Outputs: `collapse_isozymes.csv`
  - Log: `logs/collapse_isozymes_20261130_153116.log`
- **`collapse_controls.R`** — What the drop on collapsing isozymes is due to
  - Outputs: `collapse_controls.csv`
  - Log: `logs/collapse_controls_20261130_153308.log`
- **`collapse_by_group.R`** — Which isozyme group the drop on collapsing belongs to
  - Outputs: `collapse_by_group.csv`
  - Log: `logs/collapse_by_group_20261130_153652.log`
- **`isozyme_alignment.R`** — Why collapsing isozymes lowers the percentile
  - Outputs: `isozyme_alignment.csv`
  - Log: `logs/isozyme_alignment_20261130_163526.log`
- **`check_cos_within.R`** — Within-group cosines, read from collapse_by_group.csv
  - Log: `logs/check_cos_within_20261130_165049.log`
- **`norm_summary.R`** — How much larger the effect magnitudes of strategy genes are
  - Outputs: `norm_summary.csv`
  - Log: `logs/norm_summary_20261203_140533_5973167.log`
- **`confound_controls.R`** — Three remaining confounders that could create coherence
  - Outputs: `confound_controls.csv`
  - Log: `logs/confound_controls_20261203_160409_5973349.log`
- **`ion_collapse.R`** — Whether redundancy among the ions creates the coherence
  - Log: `logs/ion_collapse_20261203_162554_5973401.log`
- **`ion_collapse_merge.R`** — Merges the ion_collapse_*.csv files into one
  - Outputs: `ion_collapse.csv`
- **`pathway_collapsed.R`** — Strategies against pathways, with isozymes collapsed on both sides
  - Outputs: `pathway_collapsed.csv`
  - Log: `logs/pathway_collapsed_20261130_171735_5968902.log`
- **`truncation_interaction.R`** — Whether truncation acts oppositely on strategies and pathways
  - Outputs: `truncation_interaction.csv`
  - Log: `logs/truncation_interaction_20261130_163801.log`

### Figures

- **`fig1_overview.R`** — Figure 1: outline of the analysis (two-column figure*)
  - Outputs: `fig1_overview.pdf`, `fig1_overview.png`
  - Log: `logs/fig1_overview_20261130_163911.log`
- **`fig2_stage1.R`** — Figure 2: the strong-demand result (single column)
  - Outputs: `fig2_stage1.pdf`, `fig2_stage1.png`
  - Log: `logs/fig2_stage1_20261130_152824.log`
- **`fig3_coherence.R`** — Figure 3: the distribution of percentiles and the five controls
  - Outputs: `fig3_coherence.pdf`, `fig3_coherence.csv`, `numbers.tex`
  - Log: `logs/fig3_coherence_20261130_172053.log`
- **`fig4_rank.R`** — Figure 4: truncation of the ion mode and the difference in differences
  - Outputs: `fig4_rank.pdf`
  - Log: `logs/fig4_rank_20261130_170504.log`
- **`biplot_core.R`** — The thirteen core genes on the plane of components 2 and 3
  - Outputs: `biplot_core.pdf`, `biplot_core.png`, `biplot_core.csv`
  - Log: `logs/biplot_core_20261218_173441_5994220.log`
- **`roc_coherence.R`** — How far coherence separates strategies from other sets: ROC and AUC
  - Outputs: `roc_coherence_auc.csv`, `roc_coherence_points.csv`, `roc_coherence.pdf`, `roc_coherence.png`
  - Log: `logs/roc_coherence_20261224_125531.log`

### Checks

- **`check_universe.R`** — Reconciles the ways of counting the universe
  - Outputs: `hosvd.rds`, `aux/gene_info.csv`, `tensor_all.rds`
  - Log: `logs/check_universe_20261130_173205.log`
- **`check_numbers.R`** — Recomputes every number in the paper from the sources and compares
  - Outputs: `check_numbers.csv`
  - Log: `logs/check_numbers_20261224_125558.log`
- **`check_strains.R`** — Reconciles the three ways of counting strains
  - Log: `logs/check_strains_20261203_101431.log`
- **`check_norm_gap.R`** — Compares the two forms of the effect-magnitude control
  - Outputs: `check_norm_gap.csv`
  - Log: `logs/check_norm_gap_20261203_112141.log`
- **`check_control_gaps.R`** — How much of the elevation each control reproduces
  - Outputs: `check_control_gaps.csv`
  - Log: `logs/check_control_gaps_20261203_124035.log`
- **`check_terms.R`** — Checks the text against the glossary
- **`check_coverage.R`** — Lists numbers in the paper that no check covers
- **`check_figrefs.R`** — Checks that every figure, table and panel is referenced from the text
- **`check_methods.R`** — Checks that every method used in the results is defined in the methods
- **`check_selection.R`** — Checks that each script uses the strategy set the methods declare
- **`check_methods_map.R`** — Checks that every unit of the methods names its implementation
- **`check_defs.R`** — Checks that every term introduced here is defined where it first appears
- **`check_words.R`** — Finds words that are in neither the dictionary nor the glossary
- **`check_discref.R`** — Finds paragraphs with numbers but no reference to their source
- **`verify_errata.R`** — Verifies the sources of the numbers in the report
  - Outputs: `verify_errata.txt`
  - Log: `logs/verify_errata_20261102_185922.log`

### Housekeeping

- **`run_all.R`** — Runs the analysis in order
- **`run_rest.R`** — Wrapper that resumes a run that stopped part way
  - Log: `logs/run_rest_20261130_163525_5968861.log`
- **`run_analysis_stage.R`** — Wrapper that calls the analysis stage of run_all.R
  - Log: `logs/run_analysis_stage_20261130_151912_5968745.log`
- **`make_numbers.R`** — Reads the numbers from the CSV files and writes numbers.tex
  - Outputs: `numbers.tex`
  - Log: `logs/make_numbers_20261224_125557.log`
- **`relink_logs.R`** — Relinks logs/<script>_latest.log to the most recent run
- **`setup_logging.R`** — Installs the logging that keeps runs from overwriting one another
- **`make_job.R`** — Builds a job script set for another R script from the existing one
- **`patch_selection.R`** — Returns the strategy-selection block to the declared design
- **`fix_geneside.R`** — Returns the gene-side scripts to design (b)

### Other

- **`met_points.R`** — Defines the metabolite points and the targets used in the angle tests
- **`run_fig5.R`** — Reruns the biplot and the angle analysis alone
  - Log: `logs/run_fig5_20261204_001043_5973906.log`

---

## From the numbers in the paper to the scripts

No result is quoted in this README. The same number written in two places goes
stale in one of them. Every number that appears in the paper, the script that
produced it, its output file and the outcome of checking it are in
`check_numbers.csv`, which `check_numbers.R` writes. The paper itself carries
the interpretation.

| Quantity | Script | Output |
| --- | --- | --- |
| Strategies, targets and counts by compartment | `00_download.R` | `metnetcomp/iML1515_all_minimal_strategies.csv` |
| The 2x2 structure of the replicates | `replicate_structure.R` | `replicate_structure.csv` |
| That the difference between pairs is technical | `pair_origin.R` | log |
| Reliability of each ion | `ion_quality.R` | `ion_quality_{pos,neg}.csv` |
| The strong-demand test, by target and by cluster | `analysis_final.R` | `FINAL_{target,cluster}_level.csv` |
| Percentiles of the coherence | `coherence_same_ground.R` | `coherence_same_ground.csv` |
| The pool control | `pool_control.R` | `pool_control.csv` |
| The adjacency control, and how connected a strategy is | `connectivity_control.R` | `connectivity_control.csv` |
| The control matched on effect magnitude | `norm_matched.R` | `norm_matched.csv` |
| The sweep over retained components | `rank_sweep.R` | `rank_sweep.csv` |
| The test with nested strategies collapsed into clusters | `caveat_1_revised.R` | `caveat_1_revised{,_clusters}.csv` |
| Core genes and core units | `core_genes.R`, `core_isozymes.R` | `core_genes.csv`, `core_isozymes.csv` |
| Core genes against target-specific genes | `core_vs_specific.R` | `core_vs_specific.csv` |
| The ions that component 3 reads out | `component_2_3.R` | `component_2_3_ions.csv` |
| Directions of targets against non-targets | `controllability_angle.R`, `controllability_test.R` | `controllability_angle_dedup.csv` |
| From metabolites to points (table in the methods) | `points_table.R` | `points_table.csv` |
| Ion properties of target and non-target points | `points_chem.R` | `points_chem.csv` |
| Whether coherence identifies strategies: screening and assembled sets | `search_value.R` | `search_value_{screen,greedy,strategies}.csv` |
| Subsets of minimal strategies as negatives | `subset_decoys.R` | `subset_decoys_{pairs,screen}.csv` |
| The control for the bounded scale | `subset_ceiling.R` | `subset_ceiling.csv` |
| Pairing a strategy with its own target (interaction) | `interaction_test.R` | `interaction_test.csv` |
| Whether alternative genes form AND groups | `verify_alt_semantics.R` | `alt_semantics.csv` |
| Expansion over the alternative genes | `fetch_alternatives.R` | `alternatives.csv`, `expansion.csv` |
| Swapping the representative of a complex | `swap_representative.R`, `swap_by_gene.R` | `swap_representative.csv`, `swap_by_gene.csv` |
| Within-group cosines and leave-one-out for isozymes | `isozyme_alignment.R` | `isozyme_alignment.csv` |
| Within-group cosine and the effect of collapsing, group by group | `collapse_by_group.R`, `check_cos_within.R` | `collapse_by_group.csv` |
| Strategies against pathways with both sides collapsed | `pathway_collapsed.R` | `pathway_collapsed.csv` |
| The difference in differences under truncation | `truncation_interaction.R` | `truncation_interaction.csv` |
| Collapsing redundant ions | `ion_collapse.R` then `ion_collapse_merge.R` | `ion_collapse.csv` |
| Acquisition order, chromosomal position and growth | `confound_controls.R` | `confound_pairs.csv`, `confound_controls.csv` |
| The share each control reproduces | `check_control_gaps.R` | `check_control_gaps.csv` |
| Effect magnitude of the genes used by strategies | `norm_summary.R` | `norm_summary.csv` |
| Strains and genes in the universe | `check_universe.R` | standard output |
| Where the three strain counts come from | `check_strains.R` | standard output |
| The macros the paper uses | `make_numbers.R` | `numbers.tex` |
| Ranking strategies by coherence: ROC and AUC | `roc_coherence.R` | `roc_coherence_{auc,band,points}.csv` |

## Checks

| Check | Script | Output |
| --- | --- | --- |
| Every number in the paper against its source | `check_numbers.R` | `check_numbers.csv` |
| Numbers in the text that no check covers | `check_coverage.R` | `check_coverage.csv` |
| The text against the glossary | `check_terms.R` | `check_terms.csv` |
| That each term introduced here is defined where it first appears | `check_defs.R` | standard output |
| Words in neither the dictionary nor the glossary | `check_words.R` | standard output |
| Paragraphs with numbers but no reference to their source | `check_discref.R` | standard output |
| That every method used is defined in the methods | `check_methods.R` | standard output |
| That every figure, table and panel is referenced | `check_figrefs.R` | standard output |
| That every pointer to the supplementary material resolves | `check_supplrefs.R` | standard output |
| That each script uses the declared strategy set | `check_selection.R` | standard output |
| That each unit of the methods names its implementation | `check_methods_map.R` | standard output |
| Relinks `_latest.log` to the most recent run | `relink_logs.R` | standard output |

The checks that read the paper sources expect the `.tex` files of the
manuscript, which are not part of this repository.

## Working notes

`notes/` holds the working records kept while the analysis was carried out:
the outline of the paper, the audits of the methods and results, the list of
threats considered, and the errata of an earlier report. They are in Japanese
and are not needed to reproduce anything. `glossary.md` and `methods_map.md`
stay at the top level because the check scripts read them.

---

## License and citation

The code is under the MIT License (`LICENSE`). The data follow the terms of
their providers; see *Getting the data* above.

The paper is under review. `CITATION.cff` will be updated once it appears.
