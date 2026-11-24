# VIDO figure scripts

Copies of scripts used for the requested VIDO project figures on 21–23 November 2026. Originals remain in their source locations. `project_scripts/` preserves the source directory structure; `figure_workflows/` contains the temporary plotting and formatting scripts used during this work.

These are working copies, not yet a self-contained reproducible GitHub repository. Some scripts use absolute paths, depend on other scripts or data files outside this folder, or write to `/tmp`. Some temporary workflows depend on other workflows in this folder. Earlier one-off commands run directly in the shell may not be represented as standalone scripts. Review paths, dependencies, input data, and publication permissions before upload. Figure PNGs and research data are not included.

## Copied files

- `project_scripts/replicate_comparison/analyze_replicates.py`
- `project_scripts/replicate_comparison/create_replicate_colored_frequency_scatter.py`
- `project_scripts/replicate_comparison/IGHV/create_ighv_summary_colored_by_animal.py`
- `project_scripts/replicate_comparison/IGHV/create_ighv_replicate_colored_tissue_summary.py`
- `project_scripts/replicate_comparison/Isotype/create_isotype_summary_colored_by_animal.py`
- `project_scripts/replicate_comparison/CDRH3_length/create_cdrh3_length_summary_colored_by_animal.py`
- `project_scripts/replicate_comparison/CDRH3_Isotype/create_cdrh3_isotype_summary_colored_by_animal.py`
- `project_scripts/replicate_comparison/diversity/create_combined_animal_replicate_diversity_figure.py`
- `project_scripts/replicate_comparison/diversity/add_pooled_clonotype_diagnostics.py`
- `project_scripts/replicate_comparison/diversity/targeted_pooled_replicate_comparisons/plot_targeted_shannon_simpson_dots.py`
- `project_scripts/replicate_comparison/diversity/targeted_pooled_replicate_comparisons/replot_cpp_diversity_dots_font23.py`
- `project_scripts/replicate_comparison/diversity/targeted_pooled_replicate_comparisons/replot_dpp_diversity_dots_font23.py`
- `project_scripts/replicate_comparison/diversity/targeted_pooled_replicate_comparisons/replot_cpp_rank_by_group_font23.py`
- `project_scripts/replicate_comparison/diversity/targeted_pooled_replicate_comparisons/replot_dpp_rank_by_group_font23.py`
- `project_scripts/replicate_comparison/diversity/targeted_pooled_replicate_comparisons/replot_cpp_rank_rarefaction_labels.py`
- `project_scripts/IGHV_pooled/create_individual_cpp_animal_stacked.py`
- `project_scripts/IGHV_pooled/create_individual_dpp_animal_stacked.py`
- `project_scripts/IGHV_pooled/create_individual_d51_tissues_animal_stacked.py`
- `project_scripts/IGHV_pooled/create_missing_animal_comparisons.py`
- `project_scripts/IGHV_pooled/create_wrCPP_wrDPP1_IGHV_pie_grid.py`
- `project_scripts/IGHV_pooled/analyze_ighv_pooled_genes.py`
- `project_scripts/vido_sc/IGHV/replot_sc_ighv_animal_tissue_font23.py`
- `project_scripts/cdrh3_isotype_pooled/create_cdrh3_isotype_animal_comparisons.py`
- `project_scripts/cdrh3_color_style.py`
- `project_scripts/cdrh3_pooled/analyze_cdrh3_pooled.py`
- `project_scripts/CPP-CPPdofS/CPP_CPPdofS_all/ClusterAnimal_CPP_CPPdofS_all_ANALYSIS_28-07-2026_94pct/replot_cpp_cppdofs_upset_font23.py`
- `project_scripts/CPP-CPPdofS/CPP_all/ClusterAnimal_CPP_all_ANALYSIS_28-07-2026_94pct/replot_cpp_three_animal_venn_font23.py`
- `project_scripts/CPP-CPPdofS/CPPdofS_all/ClusterAnimal_CPPdofS_all_ANALYSIS_28-07-2026_94pct/replot_cppdofs_three_animal_venn_font23.py`
- `project_scripts/dpp_all/ClusterAnimal_all_dpp_ANALYSIS_23-07-2026_94pct/replot_dpp_upset_font23.py`
- `project_scripts/dpp_all/ClusterAnimal_all_dpp_ANALYSIS_23-07-2026_94pct/replot_dpp_tissue_venns_font23.py`
- `project_scripts/all_tissues_D51/animal47/ClusterAnimal_animal47_d51_all_tissue_clean_ANALYSIS_17-07-2026_94pct/replot_animal47_tissue_upset_font23.py`
- `project_scripts/all_tissues_D51/animal48/ClusterAnimal_animal48_d51_all_tissue_clean_ANALYSIS_17-07-2026_94pct/replot_animal48_tissue_upset_font23.py`
- `project_scripts/all_tissues_D51/animal49/ClusterAnimal_animal49_d51_all_tissue_clean_ANALYSIS_17-07-2026_94pct/replot_animal49_tissue_upset_font23.py`
- `project_scripts/all_tissues_D51/all_animal_d51/ClusterAnimal_d51_all_animal_ANALYSIS_05-08-2026_94pct/replot_all_animals_tissue_upset_font23.py`
- `project_scripts/all_clustering/ClusterAnimal_CDR3_Annotated4Clustering_HEAVY_minusgl_ANALYSIS_12-08-2026_94pct/create_rarefied_animal_sample_replicate_venns.py`
- `project_scripts/all_clustering/ClusterAnimal_CDR3_Annotated4Clustering_HEAVY_minusgl_ANALYSIS_12-08-2026_94pct/create_rarefied_replicate_jaccard_venns.py`
- `project_scripts/all_clustering/ClusterAnimal_CDR3_Annotated4Clustering_HEAVY_minusgl_ANALYSIS_12-08-2026_94pct/create_rarefied_tissue_pair_jaccard_venns.py`
- `project_scripts/all_clustering/ClusterAnimal_CDR3_Annotated4Clustering_HEAVY_minusgl_ANALYSIS_12-08-2026_94pct/cluster_sharing_venn/plot_d51_all_tissue_exact_intersections_grid.py`
- `project_scripts/all_clustering/ClusterAnimal_CDR3_Annotated4Clustering_HEAVY_minusgl_ANALYSIS_12-08-2026_94pct/cluster_sharing_venn/animal_sample_replicate_venn_rarefied_jaccard/tissue_pair_rarefied_jaccard/replot_animal47_cpp_venn_title.py`
- `project_scripts/all_clustering/ClusterAnimal_CDR3_Annotated4Clustering_HEAVY_minusgl_ANALYSIS_12-08-2026_94pct/cluster_sharing_venn/animal_sample_replicate_venn_rarefied_jaccard/tissue_pair_rarefied_jaccard/replot_all_tissue_pair_venn_titles.py`
- `figure_workflows/relabel_venn_grids.py`
- `figure_workflows/relabel_targeted.py`
- `figure_workflows/relabel_tissue_venns.py`
- `figure_workflows/relabel_venn_backup.py`
- `figure_workflows/relabel_ighv_remaining.py`
- `figure_workflows/relabel_ighv_pooled_plots.py`
- `figure_workflows/bold_ighv_two.py`
- `figure_workflows/bold_ighv_iln.py`
- `figure_workflows/bold_ighv_d51.py`
- `figure_workflows/bold_ighv_pbmc.py`
- `figure_workflows/bland_replot.py`
- `figure_workflows/replot_cpp_rarefaction.py`
- `figure_workflows/replot_dpp_rarefaction.py`
- `figure_workflows/replot_iln_rarefaction.py`
- `figure_workflows/replot_cluster_rank.py`
- `figure_workflows/replot_dpp_cluster_rank.py`
- `figure_workflows/replot_iln_cluster_rank.py`
- `figure_workflows/replot_isotype_length.py`
- `figure_workflows/replot_isotype_dpp.py`
- `figure_workflows/replot_isotype_iln.py`
- `figure_workflows/replot_isotype_d51_all.py`
- `figure_workflows/replot_all_animals_cluster_rank.py` — all-animal D51 rank-abundance figure formatting.
- `figure_workflows/replot_d51_rarefaction_by_animal.py` — D51 rarefaction curves by animal with updated labels.
- `project_scripts/vido_sc/isotype/create_single_cell_isotype_stacked.py` — single-cell isotype stacked plot.
- `project_scripts/vido_sc/isotype/create_animal_isotype_stacked.py` and `create_animal_split_isotype_pie_grid.py` — by-animal isotype plot and color definitions.
- `project_scripts/vido_sc/Isotye-CDRH3/replot_sc_isotype_cdrh3_tissue_font23.py` — single-cell isotype CDRH3 tissue plot.
- `project_scripts/vido_sc/UL-SC/plot_ul_sc_fraction_by_animal_tissue.py` — ultralong single-cell fraction by animal and tissue.
- `project_scripts/analysis_ivis/sc_wr_clustering/re-diversity/` — single-cell paired diversity plot and analysis dependency.
- `figure_workflows/replot_wr_sc_cluster_rank_highlight.py` — WR/SC cluster rank plot with single-cell highlights.
