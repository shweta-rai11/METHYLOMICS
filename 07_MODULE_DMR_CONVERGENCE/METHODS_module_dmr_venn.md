# 2.DD Module-DMR Convergence Check (Venn Overlap)

## 2.DD.1 Rationale

The enrichment test in the WGCNA stage asked whether each RA-associated module, taken as a whole, was statistically enriched for the DMP/DMR biomarker panel. This stage asks a narrower, descriptive question for each sex's single most significant module: how many of its CpGs physically lie inside a genome-wide-significant DMR, and how many do not. It is a convergence check between two independently derived lines of evidence, network-based module membership and region-level differential methylation, shown as a two-set Venn diagram and reported as plain overlap counts.

This stage is not a feature-selection step. No ranking rule, ratio or inclusion threshold is applied to produce a candidate list for downstream modelling. It identifies which CpGs carry convergent evidence and reports how many there are. Whether and how that overlap is used later is a separate decision. Deriving co-methylation modules and differential methylation results independently and then cross-referencing them for convergent candidates follows Wang et al. (2021), who ran WGCNA and an epigenome-wide/DMR analysis separately in a monozygotic-twin depression study and treated genes identified by both as convergent candidates.

## 2.DD.2 Methods

The check was performed separately in females and in males, using the same procedure in each sex and the same training-fold samples on which that sex's modules and DMRs had been built.

Selection of the module. In each sex, the post-hoc-consolidated module set was filtered to non-grey modules, sorted by module-trait FDR in ascending order, and the top-ranked module was carried forward. All CpGs assigned to that module formed the module set.

Definition of the DMR CpG set. In each sex, significant DMRs were defined as those reaching region-level Benjamini-Hochberg FDR < 0.05 in that sex. Because a DMR is a genomic interval rather than a CpG identifier, module CpGs could not be matched to DMRs by name as in a DMP comparison. Instead, every array probe with a resolved hg19 chromosome and base-pair position in the ChAMPdata probe annotation was tested for falling inside at least one significant DMR interval on the same chromosome, using a genomic-interval overlap test (data.table::foverlaps). Probes without a resolved position were excluded. A CpG was counted once regardless of how many DMRs it fell in. The resulting CpGs formed the DMR set.

Choice of background. A two-set Venn diagram requires two sets of the same kind. The module set is drawn only from the 20,000-probe WGCNA network, whereas the DMR set was built array-wide, from all position-resolved probes rather than only the 20,000 network probes. This gives the DMR circle its own independent, correctly sized background. As a consequence, the two circles are not nested subsets of one shared universe. A CpG in the DMR-only region may lie outside the WGCNA network altogether, or inside the network but in a different module. That reflects a difference in background, not disagreement between the methods. The overlap, the CpGs present in both sets, is the quantity of interest and is expressed as a count and as a percentage of the module.

Overlap and outputs. In each sex, the overlap was computed as the intersection of the module set and the DMR set. The overlapping CpG identifiers were exported as a table. In the male stratum, a second table was also produced listing each overlapping CpG with the DMR it falls in, that DMR's gene annotation, FDR, mean methylation difference and number of CpGs.

Venn diagrams. One two-set Venn diagram was drawn per sex with VennDiagram::draw.pairwise.venn, showing the module set, the DMR set and their intersection. Diagrams were drawn schematically rather than area-proportionally (scaled = FALSE, ext.text = FALSE), because a proportional layout leaves a thin overlap slice unable to hold its own count and forces the number outside the circles. The schematic setting was applied to both sexes so that every count sits inside its own region. The counts are printed as plain numbers regardless of circle size, so the rendering does not misrepresent the result.

---

## 2.DD.3 Results

<span style="color:red">![Figure 2.DD.1: Venn diagram, female blue module vs. significant DMRs](07_MODULE_DMR_CONVERGENCE/FIGURE/venn_female_blue_module_vs_dmr.png) ![Figure 2.DD.2: Venn diagram, male darkgrey module vs. significant DMRs](07_MODULE_DMR_CONVERGENCE/FIGURE/venn_male_darkgrey_module_vs_dmr.png)

**Figure 2.DD.1-7.2.** Two-set Venn overlap between each sex's most significant consolidated WGCNA module and all array CpGs lying inside a genome-wide-significant DMR in that sex (Table 2.DD.1). Circles are schematic, not area-proportional.</span>

Table 2.DD.1. Most significant module versus significant-DMR CpGs, by sex.

| **Stratum** | **Module** | **Module r (FDR)** | **Module CpGs** | **Significant DMRs** | **DMR CpGs (array-wide)** | **Overlap** | **Overlap (% of module)** | **DMRs containing ≥1 module CpG** |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Female | blue | 0.298 (1.8x10^-7) | 9,820 | 2,654 / 3,851 tested | 16,501 | 864 | 8.8% | 565 (21.3%) |
| Male | darkgrey | 0.260 (0.014) | 9,865 | 2,375 / 3,652 tested | 15,410 | 733 | 7.4% | 487 (20.5%) |

In the female stratum, the most significant consolidated module was blue (9,820 CpGs, r = 0.298 with RA status, FDR = 1.8x10^-7). Of its CpGs, 864 (8.8%) fell inside one of the 2,654 significant female DMRs, and the remaining 8,956 did not. The 864 overlapping CpGs were spread across 565 distinct DMRs, about one fifth of all significant female DMRs. Of the 16,501 array CpGs inside a significant female DMR, 15,637 were not in the blue module, either because they were outside the 20,000-probe network or because they belonged to another module.

In the male stratum, the most significant consolidated module was darkgrey (9,865 CpGs, r = 0.260, FDR = 0.014). This module reached FDR < 0.05 only in the consolidated seven-module set. In the full 40-module set no male module reached FDR < 0.05, and the consolidated result reflects the smaller Benjamini-Hochberg denominator rather than a change in the underlying correlation. Of the darkgrey CpGs, 733 (7.4%) fell inside one of the 2,375 significant male DMRs, spread across 487 distinct DMRs (20.5%), and 9,132 did not. Of the 15,410 array CpGs inside a significant male DMR, 14,677 were outside the darkgrey module.

The two sexes therefore showed a similar degree of convergence, with roughly 7 to 9% of the top module lying inside a significant DMR and roughly one fifth of significant DMRs containing at least one top-module CpG. In both sexes the overlapping CpGs sat almost entirely in DMRs that were hypermethylated in RA (782 of 864 female CpGs, 90.5%; 666 of 733 male CpGs, 90.9%, by the DMR mean difference), consistent with the positive module-trait correlation in each sex, where a higher module eigengene accompanies RA. Because significant DMRs shared a small number of tied region-level FDR values (minimum 0.032 in females and 0.044 in males), ranking overlapping DMRs by significance was uninformative, and they are instead ranked by how many top-module CpGs they contain. In females the most represented DMRs were at HCG14 and PPT2/PPT2-EGFL8/PRRT1 (six blue-module CpGs each), followed by TARBP1, RPS24, SLC3A2/SNHG1, TAPBP/ZBTB22 and WRN/PURG (five each). In males the most represented were APOM/BAG6 (eleven darkgrey-module CpGs), TRIM27 and MIR219-1/RING1 (six each), and the HOXB3/HOXB5/HOXB6 cluster, RPTOR and BRD2 (five each). In both sexes several of the most represented DMRs lie within the extended MHC region on chromosome 6 (HCG14, PPT2, TAPBP in females; APOM/BAG6, TRIM27, RING1, BRD2 in males). The overlapping CpG lists are provided as supplementary tables and are carried forward unchanged, without any selection applied at this stage.

<!-- Provenance: 07_MODULE_DMR_CONVERGENCE/FIGURE/venn_{female_blue,male_darkgrey}_module_vs_dmr.png and TABLE/{blue,darkgrey}_module_x_dmr_common_probes_{female,male}.csv, darkgrey_module_x_male_significant_dmr.csv, from the 2026-09-16 training-fold rerun (logs leakagefix_07_01_female_20260916_211231.log, leakagefix_07_02_male_20260916_211235.log). The Aug-2 black/cyan figures in FIGURE/ are from the pre-leakage-fix run and are superseded. -->

---

## References

Wang, W., Li, W., Wu, Y., Tian, X., Duan, H., Li, S., Tan, Q., & Zhang, D. (2021). Genome-wide DNA methylation and gene expression analyses in monozygotic twins identify potential biomarkers of depression. *Translational Psychiatry*, 11, 416.

---
