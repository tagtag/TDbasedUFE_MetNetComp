###############################################################################
## make_readme.R — README.md を生成する
##
## なぜ生成するか:
##   スクリプトの一覧と説明を手で書くと必ずずれる。各スクリプトの冒頭コメントと
##   logs/ の実物から機械的に組み立てる。
##
## 手書きの部分:
##   HEAD   冒頭、データの入手、再現手順、実行環境
##   NUMS   論文の量とスクリプトの対応表、点検の一覧
##
## 結果の数値は書かない（2026-12-04）。以前は数値と結果のまとめを手で書いていたが、
## どの照合にもかかっておらず、本文を直しても README が古いまま残った。
## 数値は check_numbers.csv、解釈は論文本文が持つ。
##
## README は英語で書く（2026-12-22）。論文の Data and Code Availability から
## 直接辿られるため。スクリプト本体のコメントと画面に出る文は日本語のままなので、
## 見出しの英語は TITLE_EN に持たせ、各 .R には触れない。TITLE_EN にない
## スクリプトは日本語の冒頭行のまま出し、最後に名前を並べて知らせる。
##
## Rscript make_readme.R  -> README.md
###############################################################################

## run_all.R の段階に合わせる
PHASE <- list(
  "Acquiring the data" = c("00_download", "get_raw",
      "download_fuhrer_metnetcomp", "check_raw_labels"),
  "Building and decomposing the tensor" = c("build_raw_tensor", "build_tensor",
      "assemble_tensor", "hosvd"),
  "Properties of the data" = c("replicate_structure", "pair_origin",
      "ion_quality", "choose_transform", "variance_components",
      "ion_side_resolution", "resolution_vs_rank"),
  "Demanding reproduction of the predicted outcome" = c("check_and_first_test",
      "analysis_main", "analysis_main2", "analysis_block", "analysis_exact",
      "analysis_controls", "analysis_cluster_calibrated", "analysis_final",
      "metabolite_direct", "diff_a_metabolites", "auc_validation"),
  "Coherence" = c("strategy_enrichment", "strategy_enrichment2",
      "strategy_enrichment3", "coherence_same_ground", "pool_control",
      "connectivity_control", "norm_matched", "rank_sweep", "caveats_1_2",
      "caveat_1_revised", "recheck_cyto", "core_vs_specific", "core_genes",
      "subsystem_validation", "what_moves"),
  "Identifying the components" = c("component_readout", "component_readout2",
      "component_sanity", "component_2_3"),
  "Where the targets lie" = c("interaction_test", "angles", "controllability",
      "controllability_angle", "controllability_test", "points_table",
      "points_chem", "search_value", "subset_decoys", "subset_ceiling",
      "consume_hypothesis", "target_direction", "target_shortlist"),
  "Alternative genes, complexes and isozymes" = c("isozyme_census",
      "fetch_alternatives", "verify_alt_semantics", "core_as_complex",
      "swap_representative", "swap_by_gene", "core_isozymes",
      "collapse_isozymes", "collapse_controls", "collapse_by_group",
      "isozyme_alignment", "check_cos_within", "norm_summary",
      "confound_controls", "ion_collapse", "ion_collapse_merge",
      "pathway_collapsed", "truncation_interaction"),
  "Figures" = c("fig1_overview", "fig2_stage1", "fig3_coherence", "fig4_rank",
      "biplot_core", "roc_coherence"),
  "Checks" = c("check_universe", "check_numbers", "check_strains",
      "check_norm_gap", "check_control_gaps", "check_terms", "check_coverage",
      "check_figrefs", "check_methods", "check_selection", "check_methods_map",
      "check_defs", "check_words", "check_discref", "check_supplrefs",
      "verify_errata"),
  "Housekeeping" = c("run_all", "run_rest", "run_analysis_stage",
      "make_numbers", "relink_logs", "setup_logging", "make_job",
      "patch_selection", "patch_suppl_checks", "fix_geneside", "make_readme",
      "convert_xls"))

## スクリプトの見出しの英訳。鍵は拡張子を外した名前。
TITLE_EN <- c(
  "00_download" = "Downloads every public data set the reproduction needs",
  "analysis_block" = "Block-preserving shuffle and aggregation by target",
  "analysis_cluster_calibrated" = "Calibrated cluster-level test",
  "analysis_controls" = "Checks on possible confounders",
  "analysis_exact" = "Target-level test against an exact null",
  "analysis_final" = "Final version of the strong-demand test",
  "analysis_main" = "MetNetComp predictions against the Fuhrer 2017 metabolome",
  "analysis_main2" = "Revised version of analysis_main.R",
  "angles" = "Where the targets lie in the low-dimensional representation",
  "angles_sets" = "Checks that the three collections of directions rest on the same footing",
  "assemble_tensor" = "Concatenates positive and negative ions into the tensor to decompose",
  "auc_validation" = "Repeats the analysis with an effect size (AUC)",
  "biplot_core" = "The thirteen core genes on the plane of components 2 and 3",
  "build_raw_tensor" = "Stores the raw intensities for the tensor without collapsing",
  "build_tensor" = "Assembles the tensor from the raw intensities, untransformed",
  "caveat_1_revised" = "Reworking of caveat 1, with the dependence on set size quantified",
  "caveats_1_2" = "Caveat 1 (multiplicity) and caveat 2 (reversal in small strategies)",
  "check_and_first_test" = "Self-contained version of the first test",
  "check_control_gaps" = "How much of the elevation each control reproduces",
  "check_cos_within" = "Within-group cosines, read from collapse_by_group.csv",
  "check_coverage" = "Lists numbers in the paper that no check covers",
  "check_defs" = "Checks that every term introduced here is defined where it first appears",
  "check_discref" = "Finds paragraphs with numbers but no reference to their source",
  "check_figrefs" = "Checks that every figure, table and panel is referenced from the text",
  "check_methods" = "Checks that every method used in the results is defined in the methods",
  "check_methods_map" = "Checks that every unit of the methods names its implementation",
  "check_norm_gap" = "Compares the two forms of the effect-magnitude control",
  "check_numbers" = "Recomputes every number in the paper from the sources and compares",
  "check_raw_labels" = "Inspects the sample labels of the raw files",
  "check_selection" = "Checks that each script uses the strategy set the methods declare",
  "check_strains" = "Reconciles the three ways of counting strains",
  "check_supplrefs" = "Checks the pointers from the main text to the supplementary material",
  "check_terms" = "Checks the text against the glossary",
  "check_universe" = "Reconciles the ways of counting the universe",
  "check_words" = "Finds words that are in neither the dictionary nor the glossary",
  "choose_transform" = "Chooses the transform from the data",
  "coherence_same_ground" = "Measures pathways and strategies on the same footing",
  "collapse_by_group" = "Which isozyme group the drop on collapsing belongs to",
  "collapse_controls" = "What the drop on collapsing isozymes is due to",
  "collapse_isozymes" = "Whether strategies stay coherent once isozymes are collapsed",
  "component_2_3" = "What components 2 and 3 are",
  "component_readout" = "Reads out the components and fixes the signed/absolute mismatch",
  "component_readout2" = "Which ions lead each component",
  "component_sanity" = "Checks that the decomposition itself works",
  "confound_controls" = "Three remaining confounders that could create coherence",
  "connectivity_control" = "Caveat 3: coherence from being strategies, or from being connected",
  "consume_hypothesis" = "Whether the targets that work are those whose consuming enzyme is deleted",
  "controllability" = "Whether controllability of a target meets its main effect in the data",
  "controllability_angle" = "Measures controllability as an angle instead",
  "controllability_test" = "Controllability: one test fixed in advance",
  "convert_xls" = "Converts the distributed spreadsheets",
  "core_as_complex" = "Whether the core genes are complex representatives",
  "core_genes" = "Identifies the repertoire of genes used again and again",
  "core_isozymes" = "Whether isozymes are among the thirteen core genes",
  "core_vs_specific" = "Whether the coherence of a strategy reduces to that of the core",
  "diff_a_metabolites" = "Differences on the metabolite side",
  "download_fuhrer_metnetcomp" = "Fuhrer et al. 2017 metabolome against MetNetComp strategies",
  "fetch_alternatives" = "Fetches the alternative genes and fixes the expansion factor",
  "fig1_overview" = "Figure 1: outline of the analysis (two-column figure*)",
  "fig2_stage1" = "Figure 2: the strong-demand result (single column)",
  "fig3_coherence" = "Figure 3: the distribution of percentiles and the five controls",
  "fig4_rank" = "Figure 4: truncation of the ion mode and the difference in differences",
  "fix_geneside" = "Returns the gene-side scripts to design (b)",
  "get_raw" = "Fetches the raw intensity files; run where the network is reachable",
  "hosvd" = "Higher-order singular value decomposition",
  "interaction_test" = "Whether a strategy carries information about its own target",
  "ion_collapse" = "Whether redundancy among the ions creates the coherence",
  "ion_collapse_merge" = "Merges the ion_collapse_*.csv files into one",
  "ion_quality" = "Reliability of every ion",
  "ion_side_resolution" = "Whether the ion-side sets can distinguish subsystems at all",
  "isozyme_alignment" = "Why collapsing isozymes lowers the percentile",
  "isozyme_census" = "Isozymes in iML1515 and an upper bound on the expansion factor",
  "make_job" = "Builds a job script set for another R script from the existing one",
  "make_numbers" = "Reads the numbers from the CSV files and writes numbers.tex",
  "make_proposals" = "Builds the grant application documents",
  "make_readme" = "Generates this README",
  "met_points" = "Defines the metabolite points and the targets used in the angle tests",
  "metabolite_direct" = "Reads the metabolite side directly",
  "norm_matched" = "Whether coherence follows from selecting genes of large effect",
  "norm_summary" = "How much larger the effect magnitudes of strategy genes are",
  "pair_origin" = "What separates replicates 1,2 from replicates 3,4",
  "patch_selection" = "Returns the strategy-selection block to the declared design",
  "patch_suppl_checks" = "Brings the supplementary material into the text checks",
  "pathway_collapsed" = "Strategies against pathways, with isozymes collapsed on both sides",
  "points_chem" = "Whether target and non-target points differ in the properties of their ions",
  "points_table" = "From the metabolites of iML1515 to the points used in the angle tests",
  "pool_control" = "Whether the coherence is a property of the strategies or of the pool",
  "rank_sweep" = "Does the decomposition do work: a sweep over the ion-mode rank",
  "recheck_cyto" = "Whether the result holds under the declared design",
  "relink_logs" = "Relinks logs/<script>_latest.log to the most recent run",
  "replicate_structure" = "Whether the four replicates are exchangeable or 2x2",
  "resolution_vs_rank" = "Whether the lack of specificity is biology or measurement resolution",
  "roc_coherence" = "How far coherence separates strategies from other sets: ROC and AUC",
  "run_all" = "Runs the analysis in order",
  "run_analysis_stage" = "Wrapper that calls the analysis stage of run_all.R",
  "run_fig5" = "Reruns the biplot and the angle analysis alone",
  "run_rest" = "Wrapper that resumes a run that stopped part way",
  "search_value" = "Whether coherence can guide a search for strategies",
  "setup_logging" = "Installs the logging that keeps runs from overwriting one another",
  "strategy_enrichment" = "First attempt: whether the genes of a strategy align on the strain-mode vectors",
  "strategy_enrichment2" = "First attempt, revised: corrects the null population",
  "strategy_enrichment3" = "First attempt, final: top 20 strain-mode ranks, nested sets collapsed",
  "subset_ceiling" = "Whether the drop from parent to subset is a ceiling effect",
  "subset_decoys" = "Whether coherence separates a minimal strategy from its own subsets",
  "subsystem_validation" = "Whether subsystem enrichment matches the subsystem itself",
  "swap_by_gene" = "Which subunit the drop on swapping the representative is due to",
  "swap_representative" = "Whether the result depends on which representative is listed",
  "target_direction" = "Whether the target compound lies along the direction a strategy points",
  "target_shortlist" = "Candidate targets, strategy by strategy",
  "truncation_interaction" = "Whether truncation acts oppositely on strategies and pathways",
  "variance_components" = "Variance components per ion: strain, pair, within pair",
  "verify_alt_semantics" = "Whether MetNetComp's alternativeGenes are AND groups or OR groups",
  "verify_errata" = "Verifies the sources of the numbers in the report",
  "what_moves" = "What actually moves when the genes of a pathway are deleted")

###############################################################################
## 1. 走査
###############################################################################
fs <- sort(c(list.files(".", pattern = "\\.R$"), list.files(".", pattern = "\\.py$")))
fs <- setdiff(fs, "make_readme.R")
stem <- sub("\\.(R|py)$", "", fs)

head_of <- function(f) {
  x <- readLines(f, warn = FALSE, n = 60)
  x <- x[grepl("^\\s*#", x)]
  x <- sub("^\\s*#+\\s?", "", x)
  x <- x[nzchar(trimws(x)) & !grepl("^#+\\s*$", x)]
  if (!length(x)) return(list(title = "(no description)", out = character(0)))
  io <- grep("^\\s*出力", x); out <- character(0)
  if (length(io)) {
    rest <- x[io[1]:min(length(x), io[1] + 6)]
    out <- unique(unlist(regmatches(rest, gregexpr(
      "[A-Za-z0-9_./-]+\\.(csv|rds|tex|md|png|pdf|txt|html)", rest)))) }
  list(title = trimws(x[1]), out = out) }

logof <- function(s) {
  g <- list.files("logs", pattern = sprintf("^%s_.*\\.log$", s), full.names = TRUE)
  g <- g[!grepl("_latest\\.log$", g)]
  if (!length(g)) return("")
  basename(g[order(file.info(g)$mtime, decreasing = TRUE)][1]) }

INFO <- lapply(fs, head_of); names(INFO) <- stem
LOG  <- vapply(stem, logof, "")

## 見出しは英訳があればそれを使い、なければ冒頭行のまま
untranslated <- character(0)
title_of <- function(s) {
  if (!is.na(TITLE_EN[s])) return(unname(TITLE_EN[s]))
  untranslated <<- c(untranslated, s)
  INFO[[s]]$title }

###############################################################################
## 2. 手書きの部分
###############################################################################
HEAD <- '
# Validating MetNetComp against a single-deletion metabolome

Code for *What Single-Deletion Metabolomics Can and Cannot Validate in a
Growth-Coupling Gene-Deletion Database*. It tests
[MetNetComp](https://metnetcomp.github.io/database1/indexFiles/index.html), a
database of minimal gene-deletion strategies for growth-coupled production,
against the single-gene-deletion metabolome of *Escherichia coli* measured by
Fuhrer et al.\ (2017), using tensor-decomposition-based unsupervised feature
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
'

NUMS <- '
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
'

###############################################################################
## 3. 組み立て
###############################################################################
L <- c(strsplit(HEAD, "\n")[[1]],
       "## The scripts", "",
       sprintf("Last updated: %s", format(Sys.Date())), "")

used <- character(0)
for (ph in names(PHASE)) {
  mem <- intersect(PHASE[[ph]], stem)
  if (!length(mem)) next
  used <- c(used, mem)
  L <- c(L, sprintf("### %s", ph), "")
  for (s in mem) { z <- INFO[[s]]; f <- fs[match(s, stem)]
    L <- c(L, sprintf("- **`%s`** — %s", f, title_of(s)))
    if (length(z$out))
      L <- c(L, sprintf("  - Outputs: %s", paste(sprintf("`%s`", z$out), collapse = ", ")))
    if (nzchar(LOG[[s]])) L <- c(L, sprintf("  - Log: `logs/%s`", LOG[[s]])) }
  L <- c(L, "") }

rest <- setdiff(stem, used)
if (length(rest)) {
  L <- c(L, "### Other", "")
  for (s in rest) {
    L <- c(L, sprintf("- **`%s`** — %s", fs[match(s, stem)], title_of(s)))
    if (nzchar(LOG[[s]])) L <- c(L, sprintf("  - Log: `logs/%s`", LOG[[s]])) }
  L <- c(L, "") }

L <- c(L, "---", strsplit(NUMS, "\n")[[1]])

writeLines(L, "README.md")
cat(sprintf("README.md を書きました（%d 行、スクリプト %d 本）\n", length(L), length(fs)))
nolog <- stem[!nzchar(LOG)]
if (length(nolog))
  cat(sprintf("ログが見つからないもの（%d 本）: %s\n", length(nolog),
              paste(nolog, collapse = ", ")))
if (length(untranslated))
  cat(sprintf("見出しの英訳がないもの（%d 本）: %s\nTITLE_EN に足すこと。\n",
              length(untranslated), paste(unique(untranslated), collapse = ", ")))

## README は英語で書くと決めたので、日本語が残っていればここで止める。
## 文字の範囲で書くと LC_CTYPE=C の環境で当たらないので、UTF-8 のバイトで見る。
## 先頭バイト 0xE3--0xE9 は U+3000--U+9FFF、すなわち和文の約物・仮名・漢字にあたる。
## 本文で使う em dash（U+2014）や ×（U+00D7）は先頭バイトが違うので当たらない。
jp <- grep("[\xe3-\xe9]", L, useBytes = TRUE)
if (length(jp)) {
  cat(sprintf("README.md に日本語が %d 行残っています:\n", length(jp)))
  for (i in head(jp, 10)) cat(sprintf("  %d: %s\n", i, substr(L[i], 1, 70)))
  quit(status = 1) }
cat("README.md に日本語はありません。\n")
