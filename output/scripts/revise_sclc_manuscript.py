#!/usr/bin/env python3
from __future__ import annotations

import re
import shutil
from pathlib import Path

from docx import Document
from docx.enum.section import WD_SECTION_START
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Inches, Pt


PROJECT = Path("/Volumes/Lenovo K122/SCLC")
SOURCE = PROJECT / "修改版Integratation of  post-GWAS reveals the hidden genomic landscape of small-cell lung cancer.docx"
OUT_DIR = PROJECT / "output" / "manuscript"
PRE_ZOTERO = OUT_DIR / "SCLC_post_GWAS_inherited_risk_architecture.pre_zotero.docx"
BACKUP = OUT_DIR / "source_manuscript_before_style_revision.docx"

BODY_FONT = "Times New Roman"
BODY_SIZE = 12


ABSTRACT = {
    6: (
        "Background. Small-cell lung cancer (SCLC) remains one of the least genetically resolved "
        "smoking-related cancers. The extent to which biologically informative inherited risk signal "
        "lies below conventional genome-wide significance remains unclear."
    ),
    7: (
        "Methods. We performed a fixed-effects meta-analysis of two SCLC GWAS summary-statistics "
        "datasets and applied transfer-learning variant prioritization with InsightGWAS. Prioritized "
        "signals were examined through MAGMA and lung-specific eMAGMA, causal transcriptome-wide "
        "association analysis (cTWAS) using GTEx v8 Lung and Whole-Blood eQTL weights, AlphaGenome "
        "variant-effect scoring and Geneformer V2 in-silico knockout analysis in a SCLC single-cell "
        "reference."
    ),
    8: (
        "Results. The meta-analysis identified 272 genome-wide significant variants, with the strongest "
        "signal at rs55853698 near CHRNA5 at 15q25 (P = 1.07 x 10^-25). InsightGWAS-augmented MAGMA "
        "expanded Bonferroni-significant gene discovery from 7 to 40 genes, and lung-specific eMAGMA "
        "recovered 16 genes after weighting. cTWAS nominated 61 candidate causal genes with combined "
        "PIP > 0.5. AlphaGenome prioritized 16 regulatory hotspots among 139 variants, and Geneformer "
        "classified 30 of 36 expressed cTWAS genes as strong all-cell perturbation targets."
    ),
    9: (
        "Conclusions. The inherited SCLC risk signal was anchored by 15q25 but extended into a broader "
        "set of subthreshold loci with convergent gene-level, regulatory and single-cell perturbation "
        "evidence. These findings nominate candidate variants and genes for functional validation "
        "rather than direct clinical or phenotypic effects."
    ),
    11: (
        "Keywords: small-cell lung cancer; genome-wide association study; deep learning; "
        "variant interpretation; post-GWAS analysis."
    ),
}


INTRO = {
    13: (
        "Small-cell lung cancer (SCLC) is an aggressive neuroendocrine malignancy characterized by "
        "rapid proliferation, early metastatic dissemination and limited durability of therapeutic "
        "response. Large-scale tumour sequencing, molecular subtyping and single-cell atlasing have "
        "refined the somatic and transcriptional taxonomy of SCLC [5-9]. By contrast, the inherited "
        "component of SCLC susceptibility remains less developed. Lung cancer GWAS have consistently "
        "identified the 15q25 nicotinic acetylcholine receptor region, but SCLC-specific inherited risk "
        "analysis has yielded relatively few reproducible candidates beyond this locus [1-4]."
    ),
    14: (
        "Resolving this latent component of SCLC genetics is challenging for two reasons. First, SCLC "
        "is relatively uncommon and difficult to ascertain in large germline cohorts, leaving available "
        "GWAS datasets smaller than those available for many common cancers. Second, much of the "
        "biologically relevant inherited signal is expected to act through non-coding regulatory "
        "variation, gene expression and cell-state programs, making nearest-gene annotation and single "
        "P-value ranking insufficient for mechanistic prioritization."
    ),
    15: (
        "We therefore combined association meta-analysis with post-GWAS prioritization methods designed "
        "to test whether subthreshold SCLC signals carry organized biological information. InsightGWAS "
        "was used to prioritize variants after transfer learning from non-small-cell lung cancer, "
        "following recently described transfer-learning GWAS applications [12,13]. We then used MAGMA, "
        "lung eMAGMA, cTWAS, AlphaGenome and Geneformer to move from variant association to candidate "
        "genes, predicted regulatory effects and single-cell perturbation signatures [14,18-20]."
    ),
    16: (
        "This analysis expanded the interpretable inherited-risk map of SCLC. InsightGWAS-augmented "
        "gene-level analysis increased the number of Bonferroni-significant genes from 7 to 40. cTWAS "
        "nominated 61 genes with combined PIP > 0.5. AlphaGenome identified 139 regulatory variants "
        "and 16 pleiotropic hotspots, and Geneformer prioritized 30 of 36 expressed cTWAS genes as "
        "strong all-cell perturbation targets. These results support a multi-source candidate map for "
        "functional follow-up."
    ),
}


METHODS = {
    19: (
        "We conducted an integrated common-variant analysis of SCLC using two GWAS summary-statistics "
        "datasets comprising 3,573 cases and 400,193 controls. A third public summary-statistics "
        "dataset was evaluated only for sample-overlap diagnostics and was excluded from downstream "
        "association analyses after strong concordance with one of the primary studies. All analyses "
        "were performed on the GRCh38 reference build."
    ),
    21: (
        "Summary statistics were parsed from compressed variant call format or tab-delimited files and "
        "standardized to a common representation including chromosome, position, rs identifier, effect "
        "allele, non-effect allele, effect estimate, standard error, P value, allele frequency and "
        "sample size. Variants from legacy datasets were lifted from GRCh37 to GRCh38. Quality control "
        "removed variants with minor-allele frequency below 0.01, palindromic variants with ambiguous "
        "allele frequency between 0.4 and 0.6, non-SNP variants, duplicates and records with invalid "
        "statistics. Sample overlap was assessed by matching shared loci, harmonizing alleles and "
        "correlating study-specific Z scores. Cross-study harmonization for the two retained datasets "
        "was performed at shared genomic loci after direct and strand-flipped allele matching. "
        "Fixed-effects inverse-variance-weighted meta-analysis was applied to harmonized shared variants "
        "using METAL, and study-specific variants were retained as single-study observations [10]. "
        "Heterogeneity was summarized using Cochran's Q, heterogeneity P values and I2. Genome-wide "
        "significance was defined as P < 5 x 10^-8 and suggestive association as P < 1 x 10^-5."
    ),
    23: (
        "InsightGWAS was implemented as a transfer-learning transformer analysis to prioritize "
        "biologically plausible subthreshold variants. The model was pretrained on non-small-cell lung "
        "cancer summary statistics and fine-tuned on SCLC. Each variant was represented by 21 features "
        "spanning genomic position, association statistics, allele frequency, sample size, quantitative "
        "trait loci annotations, bulk and lung-specific eQTL annotations, open chromatin annotations, "
        "transcription-factor and conservation features, segmental duplication, prior GWAS annotation "
        "and local LD score. Positive labels were assigned to genome-wide significant variants in the "
        "target trait. When the number of positives was sparse, suggestive signals were allowed to "
        "augment the positive class during SCLC fine-tuning. Variants with P > 0.05 were used as "
        "negatives, and intermediate signals were excluded from supervised training. Negative examples "
        "were downsampled to a maximum 10:1 ratio relative to positives. The neural network mapped the "
        "21-dimensional feature vector to a 20-dimensional latent space, followed by a two-block "
        "transformer encoder with four attention heads and a feed-forward width of 64. The model was "
        "trained with binary cross-entropy loss and Adam optimization. Pretraining was run for 30 epochs "
        "at a learning rate of 0.001, and fine-tuning was run for 100 epochs at a learning rate of "
        "0.0001. A matched no-transfer transformer was trained on SCLC alone for 100 epochs at a "
        "learning rate of 0.001. All training and evaluation splits used an 80:20 partition with random "
        "seed 42."
    ),
    25: (
        "The transfer-learning model was benchmarked against logistic regression, ridge classification, "
        "MLP, XGBoost and a transformer trained without pretraining. Performance was "
        "evaluated on the held-out SCLC validation set using the area under the receiver operating "
        "characteristic curve. The fine-tuned model was then applied to the full SCLC inference set to "
        "generate variant-level InsightGWAS probabilities. High-confidence variants were defined as "
        "those with InsightGWAS probability >= 0.99. High-confidence non-genome-wide loci were defined "
        "as variants with InsightGWAS probability >= 0.99 and meta-analysis P >= 5 x 10^-8. Candidate "
        "loci were grouped using PLINK2 LD clumping where possible, with a distance-based 500-kb "
        "fallback procedure when reference-based clumping was unavailable [11]."
    ),
    27: (
        "Gene-level association analyses were performed using four complementary approaches: standard "
        "MAGMA, lung-specific eMAGMA, MAGMA with InsightGWAS weighting and eMAGMA with InsightGWAS "
        "weighting [14]. For weighted analyses, the original gene-level Z statistic was reweighted as "
        "Zweighted = Zoriginal x sqrt(w), where w denotes the variant-level InsightGWAS probability. "
        "Bonferroni thresholds were defined according to the number of genes tested within each "
        "approach. Gene-set analysis was performed on 16,809 pathway annotations, and false discovery "
        "rate correction was applied across tested pathways [24]. To contextualize novelty, all "
        "Bonferroni-significant genes across the four gene-level analyses were manually curated through "
        "PubMed title and abstract review and classified as having direct SCLC paper support, "
        "subtype-inclusive SCLC paper support, non-SCLC lung-cancer-only support or no direct SCLC paper "
        "support. Integrated candidate ranking combined association strength, InsightGWAS prioritization, "
        "gene-level significance, pathway membership and prior-study support."
    ),
    29: (
        "Causal transcriptome-wide association analysis was performed using cTWAS with GTEx v8 "
        "cis-eQTL PredictDB weights for Lung and Whole-Blood [15,18]. SNP maps were constructed from "
        "the 1000 Genomes EUR LD reference panel and intersected with GWAS variants to produce "
        "harmonized Z scores [16]. Genome-wide prior parameters were estimated jointly across tissue "
        "contexts and SNPs using the group-EM algorithm. Fine-mapping was performed region-wise with "
        "SuSiE, and gene-level PIP values were computed per tissue and under the Lung plus Whole-Blood "
        "joint model [17]. Variants in 95% credible sets from tissue eQTL-weighted regions were "
        "retained. Genes passing combined PIP > 0.5 were treated as cTWAS causal genes. The single-tissue "
        "Lung run served as a sensitivity analysis."
    ),
    31: (
        "Priority variants were defined as the union of eQTL SNPs underlying cTWAS causal genes with "
        "combined PIP > 0.5 and SNPs with SuSiE single-SNP PIP > 0.5 in non-eQTL-weighted cTWAS "
        "regions. After removing duplicated positions and non-biallelic SNPs, 139 priority variants on "
        "autosomes chr1-chr20 were retained for variant-effect scoring."
    ),
    33: (
        "Variant-effect predictions were generated with AlphaGenome v1 using CenterMaskScorer with "
        "DIFF_LOG2_SUM aggregation across 11 assay families: ATAC, DNase, RNA-seq, CAGE, PRO-cap, "
        "ChIP-histone, ChIP-TF, splice-site usage, splice-junction, splice-site and contact maps "
        "(Hi-C) [19]. Raw DIFF scores were converted to quantiles against the internal ENCODE null "
        "distribution. Variants were ranked by maximum absolute quantile DIFF across assays and by the "
        "number of assays with q >= 0.99. For the 16 top-ranked priority variants, full REF and ALT "
        "track NPZ files were retrieved at 1-bp resolution across a 32,768-bp window centred on each "
        "variant, retaining the top-ranked tracks per assay. Scoring followed the official AlphaGenome "
        "scoring recipe and per-paper ranking convention."
    ),
    35: (
        "In-silico gene knockout was performed with Geneformer V2-104M, extending the transfer-learning "
        "approach described for Geneformer [20]. The same SCLC single-cell reference used elsewhere in "
        "the post-GWAS analysis was used for perturbation analysis: the RU1215 sample from the Chan "
        "et al. SCLC atlas, comprising 3,923 cells and 24,540 genes with SCLC-A and SCLC-N subtypes "
        "annotated in obs.cell_type [9]. The dataset was rank-encoded with the V2 tokenizer after "
        "enforcement of unversioned ENSG identifiers and a per-cell-type cap of 5,000 cells. From the "
        "61 cTWAS PIP > 0.5 causal genes, we retained 36 genes expressed in at least 5% of cells in "
        "the RU1215 reference, all of which were present in the V2 vocabulary. For each knockout target, "
        "Geneformer's InSilicoPerturber was run in delete mode across three cell-type scopes: all SCLC "
        "epithelium, SCLC-A only and SCLC-N only. Perturbation magnitude per cell was quantified as the "
        "cosine shift 1 - cos(WT-CLS, KO-CLS). Per-gene and per-scope summaries included mean, sample "
        "standard deviation, median, IQR, 95% confidence interval and effect tier. Thresholds were "
        "Strong >= 1.5 x 10^-4, Moderate 5 x 10^-5 to 1.5 x 10^-4, Weak 1 x 10^-5 to 5 x 10^-5 and "
        "Minimal < 1 x 10^-5. Geneformer cosine-shift results were interpreted as zero-shot "
        "transcriptomic perturbation predictions, not phenotypic outcomes."
    ),
    37: (
        "Ensembl release 46 GTF annotations were used for gene-body mapping and cTWAS eQTL-gene "
        "lookups. Each priority variant was mapped to its highest-PIP cTWAS causal gene, with ties "
        "broken by posterior effect size. Pleiotropic classification of variants used the following "
        "assay group taxonomy: Chromatin, Expression, Epigenetic, Splicing and 3-D Genome. Circos plots "
        "were rendered with circlize, including circos.nested for nested-zoom designs, and CMplot was "
        "used for the circular Manhattan design. Variant-effect tables, bubble plots and bar plots were "
        "generated with ggplot2 and patchwork. Heatmap and legend grobs were drawn with ComplexHeatmap "
        "and grid."
    ),
}


RESULTS = {
    40: (
        "We constructed a harmonized common-variant association map for SCLC by integrating two GWAS "
        "summary-statistics datasets after genome-build harmonization, allele matching and variant-level "
        "quality control. The final association map comprised 9,266,091 variants and identified 272 "
        "genome-wide significant variants. The strongest signal mapped to rs55853698 near CHRNA5 at "
        "15q25 (P = 1.07 x 10^-25), consistent with the established CHRNA5-CHRNA3-IREB2 susceptibility "
        "region [1-4]. The genome-wide Manhattan plot showed that the 15q25 signal dominated the "
        "association results, whereas additional suggestive loci were distributed across multiple "
        "chromosomes. The quantile-quantile plot showed a genomic inflation factor of lambdaGC = 1.1513, "
        "compatible with strong locus-specific and polygenic association signal rather than an isolated "
        "single-marker effect (Figure 1)."
    ),
    46: (
        "We next asked whether biologically informative signals could be recovered among variants that "
        "did not reach conventional genome-wide significance. InsightGWAS assigned variant-level "
        "probabilities after transfer from non-small-cell lung cancer to SCLC and was used to define "
        "high-confidence non-genome-wide loci. Chromosome-scale visualization showed that prioritized "
        "variants formed localized genomic enrichments rather than a diffuse background of high scores. "
        "The 15q25 inset confirmed recovery of the known CHRNA5-CHRNA3-HYKK-CHRNB4-IREB2 core region, "
        "whereas genome-wide marker annotation identified additional high-confidence regions outside "
        "established lead loci (Figure 2)."
    ),
    47: (
        "An integrated evidence atlas of clumped high-confidence non-genome-wide loci separated "
        "candidates into convergent loci supported by association, prediction and downstream gene-level "
        "evidence; function-rich loci with dense regulatory annotations; and prediction-priority loci "
        "with high InsightGWAS probability despite comparatively weaker conventional association "
        "statistics. This stratification converted model output into an interpretable hierarchy of "
        "statistical, functional and prediction-led candidate loci."
    ),
    53: (
        "We then tested whether variant-level prioritization propagated to gene-level signal. Across "
        "four complementary analyses, standard MAGMA identified 7 Bonferroni-significant genes, lung "
        "eMAGMA identified 13, MAGMA plus InsightGWAS identified 40 and eMAGMA plus InsightGWAS "
        "identified 16. The expansion from 7 to 40 significant genes after InsightGWAS weighting "
        "indicates that transfer-learning prioritization enriched for variants that aggregated into "
        "coherent gene-level association signal rather than isolated high-probability markers (Figure 3)."
    ),
    54: (
        "Pathway analysis of the MAGMA plus InsightGWAS gene set highlighted processes related to "
        "nicotinic receptor biology, mitochondrial organization, endoplasmic reticulum organization, "
        "morphogenesis and immune activation. The leading term, nicotine effect on dopaminergic neurons, "
        "was consistent with smoking-linked SCLC biology and the dominant nicotinic receptor locus. "
        "Additional enriched terms, including mitochondrial organization, endoplasmic reticulum tubular "
        "networks, acetylcholine binding and CD8-positive alpha-beta T-cell activation, suggested that "
        "inherited SCLC susceptibility may extend across neuroendocrine, metabolic, membrane-organellar "
        "and immune-associated programs."
    ),
    60: (
        "To refine association-enriched regions into putative causal genes, we performed cTWAS using "
        "GTEx v8 Lung and Whole-Blood cis-eQTL PredictDB weights [15,18]. The group-EM model estimated "
        "tissue-level prior expression probabilities of 7.05 x 10^-3 for Lung and 6.88 x 10^-3 for "
        "Whole-Blood, compared with a non-eQTL SNP prior of 2.42 x 10^-5. This contrast indicated "
        "marked enrichment of SCLC association signal within eQTL-weighted gene space."
    ),
    61: (
        "Region-wise SuSiE fine-mapping of 1,442 EM-selected regions and 71 additional regions meeting "
        "either a genome-wide significant GWAS criterion or a non-SNP PIP > 0.5 criterion identified "
        "61 unique causal genes with combined PIP > 0.5 in the joint Lung plus Whole-Blood model. A "
        "Lung-only sensitivity analysis recovered 41 genes at the same threshold, indicating that joint "
        "tissue modelling increased discovery by approximately 50% while preserving lung-relevant signal. "
        "These cTWAS candidates formed the causal-gene set for subsequent regulatory and single-cell "
        "perturbation analyses."
    ),
    63: (
        "We next interrogated the regulatory consequences of cTWAS-implicated variation by scoring 139 "
        "priority variants across 11 AlphaGenome DIFF assay families: ATAC, DNase, RNA-seq, CAGE, "
        "PRO-cap, ChIP-histone, ChIP-TF, splice-site usage, splice-junction, splice-site and Hi-C [19]. "
        "At the high-effect threshold of q >= 0.99, many variants showed pleiotropic predicted activity "
        "across chromatin accessibility, transcriptional output and epigenetic assay groups."
    ),
    64: (
        "A circular Manhattan representation of the 139 x 11 effect matrix identified 16 per-chromosome "
        "pleiotropic hotspots, including rs12591983 near ALDH1A2, rs339060 near CALU, rs35600708 near "
        "FBP2, rs3806233 near S100A1, rs9261424 near TRIM31, rs61544471 near NAPRT and rs77385368 near "
        "CMBL. These variants were de-duplicated to the corresponding highest-PIP cTWAS genes and "
        "advanced to allele-resolved functional inspection (Figure 4)."
    ),
    70: (
        "For the 16 per-chromosome priority variants, we extracted allele-resolved AlphaGenome REF and "
        "ALT prediction tracks at 1-bp resolution across 32,768-bp windows centred on each variant. A "
        "nested-zoom circos integrated the genome-wide distribution of 139 priority variants with local "
        "ATAC, DNase, RNA-seq and CAGE predictions for each top variant. Several loci showed focal "
        "ALT-versus-REF divergence within 2 kb of the variant position, including rs3806233 near S100A1 "
        "with localized ATAC and DNase gain and rs61544471 near NAPRT with predicted epigenetic loss "
        "(Figure 5)."
    ),
    71: (
        "The innermost DIFF-quantile strip summarized the 11-assay fingerprint for each variant, whereas "
        "the central chord network linked pairs of variants sharing dominant assays among their top-three "
        "AlphaGenome scorers. This network was dominated by expression-category and epigenetic ribbons, "
        "indicating that the priority variants converged on shared expression- and histone-associated "
        "regulatory modalities rather than independent mechanisms."
    ),
    77: (
        "Finally, we performed Geneformer V2-104M zero-shot in-silico knockout for 36 cTWAS PIP > 0.5 "
        "causal genes expressed in at least 5% of cells in the RU1215 SCLC single-cell reference [9,20]. "
        "All 36 genes were present in the Geneformer V2 vocabulary, yielding a complete 36-gene by "
        "three-scope perturbation matrix across all SCLC epithelial cells, SCLC-A cells and SCLC-N cells."
    ),
    78: (
        "In the all-cell scope, mean cosine shifts ranged from 6.5 x 10^-5 for FRMD4B to 2.94 x 10^-4 "
        "for TICRR. Thirty of 36 genes reached the Strong perturbation tier, and the remaining six were "
        "classified as Moderate. The highest-ranking genes were TICRR, PNPO, RACGAP1, PTGR2, POGLUT1, "
        "SUFU, SYCE1L, CDK7, KCTD15 and MTMR2, implicating mitotic control, transcriptional dependency, "
        "cofactor metabolism, Notch-Hedgehog signalling and lipid phosphatase biology."
    ),
    79: (
        "The perturbation landscape was strongly SCLC-N-dominant. The SCLC-N scope reproduced the "
        "all-cell ranking almost exactly (Pearson r = 0.999), with 30 of 36 genes retaining Strong-tier "
        "effects. By contrast, the SCLC-A scope contained fewer cells per gene and yielded 5 Strong, "
        "21 Moderate, 2 Weak and 8 Minimal hits with wider confidence intervals. Multiple high-posterior "
        "cTWAS genes, including CDK7, SF3B3, CD151, PPP1CB, SVIP, MTHFD2, OGDH, SUFU, GPX1, TICRR, "
        "RACGAP1, NMI, PTGR2, POGLUT1 and TOP3A, reached the Strong tier in the all-cell scope, providing "
        "perturbation-level support for their posterior evidence (Figure 6)."
    ),
    85: (
        "Across the full analytic sequence, the inherited susceptibility architecture of SCLC expanded "
        "from a genome-wide significant map dominated by CHRNA5-CHRNA3-IREB2 to a candidate map supported "
        "by transfer-learning prioritization, causal eQTL fine-mapping, regulatory prediction and "
        "single-cell perturbation. Core convergent genes retained the established 15q25 biology, whereas "
        "multi-source and InsightGWAS-priority candidates nominated additional genes with statistical, "
        "regulatory or perturbation support. The final candidate set prioritizes CDK7, TICRR, RACGAP1, "
        "SF3B3, MTHFD2, SUFU, POGLUT1 and related genes as candidates for functional validation."
    ),
}


DISCUSSION = {
    87: (
        "This study refines the inherited-risk interpretation of SCLC in two ways. The first is "
        "confirmatory: the common-variant signal remains dominated by the 15q25 nicotinic receptor region, "
        "which is consistent with previous lung cancer GWAS and histology-aware analyses [1-4,32]. The "
        "second is more exploratory: weaker association signals outside this region were not random with "
        "respect to genes, pathways, predicted regulatory effects and single-cell perturbation signatures. "
        "The main contribution is therefore not the declaration of many new genome-wide significant loci, "
        "but the construction of a prioritized set of SCLC risk genes and variants for functional follow-up."
    ),
    88: (
        "The repeated recovery of 15q25 is important because it places this analysis within the most "
        "reproducible component of lung cancer susceptibility genetics. Earlier studies linked this region "
        "to lung cancer risk, nicotine dependence and the CHRNA5-CHRNA3-CHRNB4 gene cluster [1-3]. "
        "Large-scale lung cancer GWAS subsequently showed that susceptibility differs across histological "
        "subtypes, while still retaining shared smoking-related and nicotinic-receptor signals [4,32]. "
        "Our SCLC meta-analysis is concordant with that literature: the leading association near CHRNA5 "
        "supports 15q25 as the inherited-risk anchor, but the modest size of available SCLC GWAS data "
        "means that the biology outside this locus is more likely to emerge through aggregated and "
        "functional evidence than through single-marker significance alone."
    ),
    89: (
        "The gene-level results suggest that SCLC inherited risk is not limited to nicotinic receptor "
        "biology. Nicotine-related and acetylcholine-related pathways remained prominent, as expected from "
        "the 15q25 signal. However, the expanded gene and pathway set also pointed to mitochondrial "
        "organization, endoplasmic reticulum organization, immune activation and developmental programs. "
        "These themes are plausible in light of SCLC biology: tumour sequencing and transcriptional studies "
        "have emphasized rapid proliferation, neuroendocrine differentiation, subtype-specific transcription "
        "factor programs, immune heterogeneity and plastic cell states [5-9]. The present findings extend "
        "that somatic and single-cell literature by nominating inherited-risk genes that may intersect with "
        "those same biological programs."
    ),
    90: (
        "Several candidate genes connect particularly well with prior SCLC biology. CDK7 is the clearest "
        "example: SCLC has been reported to depend on transcriptional addiction, and covalent CDK7 "
        "inhibition suppressed SCLC growth in preclinical models [22]. Its prioritization here links the "
        "inherited-risk map to an experimentally supported SCLC vulnerability. Other genes point to less "
        "settled but biologically coherent hypotheses. TICRR and RACGAP1 are consistent with replication "
        "initiation and mitotic control, processes expected in a highly proliferative cancer; SF3B3 points "
        "toward RNA-processing biology; MTHFD2 suggests one-carbon metabolism; and SUFU and POGLUT1 connect "
        "the candidate set to developmental signalling. These genes should be viewed as a focused validation "
        "queue rather than as established SCLC genes."
    ),
    91: (
        "The regulatory-variant results are also consistent with the broader direction of lung cancer and "
        "cancer-risk genetics. Functional studies of lung cancer GWAS have repeatedly shown that statistical "
        "association alone is insufficient to identify the causal variant and target gene at a locus [23]. "
        "Recent cancer post-GWAS studies similarly emphasize that non-coding risk variants often act through "
        "regulatory elements and may not target the nearest gene [26,28]. In this context, the 16 "
        "AlphaGenome-prioritized hotspots are useful because they translate the SCLC candidate map into "
        "specific allele-sensitive regulatory hypotheses. The appropriate next step is experimental testing "
        "of the most pleiotropic variants in SCLC-relevant models, not textual overinterpretation of the "
        "predicted tracks."
    ),
    92: (
        "The single-cell perturbation results place several inherited-risk candidates in the context of "
        "SCLC cell states. Prior SCLC studies have separated tumours into ASCL1-, NEUROD1-, POU2F3- and "
        "YAP1-associated states and have shown that SCLC samples contain plastic, metastatic and "
        "immunosuppressed cellular programs [6-9]. Against this background, the stronger all-cell and "
        "SCLC-N perturbation signals are intriguing because they suggest that a subset of candidate genes "
        "may be more connected to NEUROD1-like transcriptional states than to the smaller SCLC-A scope in "
        "the RU1215 reference. This result is compatible with the wider single-cell genetics literature, "
        "which shows that disease-relevant genetic effects can be cell-type or cell-state specific [29,30]. "
        "It remains a hypothesis: Geneformer cosine shift measures transcriptomic remodelling in model "
        "space, not tumour growth, survival or subtype conversion [20,21]."
    ),
    93: (
        "Taken together, these results shift the interpretation of SCLC inherited risk from a single-locus "
        "story toward a candidate network of regulatory and transcriptional vulnerabilities. This resembles "
        "the logic of high-resolution post-GWAS studies in other diseases, where the most useful output is "
        "not merely a longer list of loci but a short list of variants, genes, cell states and assays for "
        "follow-up [25-27]. For SCLC, that short list is especially valuable because germline cohorts are "
        "small, tumour tissue is difficult to obtain and most candidate variants are likely to be non-coding. "
        "The analysis therefore connects inherited association statistics to experimentally tractable "
        "hypotheses about transcriptional dependency, cell-cycle control, RNA processing, metabolism "
        "and developmental signalling."
    ),
    94: (
        "Several limitations apply. First, the number of available SCLC GWAS cases remains limited. "
        "Transfer learning and multiomic integration can improve prioritization efficiency, but larger "
        "independent cohorts and multi-ancestry GWAS are still required for statistical validation. Second, "
        "InsightGWAS produces model-based prioritization probabilities rather than formal association P "
        "values, and high-probability variants should not be interpreted as genome-wide significant loci. "
        "Third, the available eQTL references may not fully represent SCLC cells of origin, tumour-state "
        "regulatory programs or treatment-induced cell states; this is a general challenge for gene-tissue "
        "fine-mapping and single-cell post-GWAS studies [30,31]. Fourth, AlphaGenome and Geneformer V2 "
        "provide computational predictions that require experimental validation. Fifth, the RU1215 "
        "single-cell reference has substantial SCLC-A/SCLC-N cell-number imbalance, which affects precision "
        "in cell-type-scope perturbation estimates. Reporter assays, base editing, CRISPR perturbation and "
        "tumour-model experiments will be needed to test the variant and gene hypotheses nominated here."
    ),
}


CAPTIONS = {
    43: (
        "Figure 1. GWAS meta-analysis and association calibration. (A) Genome-wide Manhattan plot from "
        "the fixed-effects SCLC meta-analysis, with dashed thresholds marking genome-wide and suggestive "
        "significance. Signals are dominated by the 15q25 region near CHRNA5, with additional labelled "
        "suggestive loci distributed across the autosomes. (B) Quantile-quantile plot of meta-analysis "
        "P values showing the observed distribution against expectation and the genomic inflation estimate."
    ),
    50: (
        "Figure 2. InsightGWAS prioritization of subthreshold SCLC loci. (A) Chromosome-scale atlas of "
        "non-genome-wide variants prioritized by InsightGWAS, with chromosomal bins shaded by the density "
        "of variants exceeding the prioritization threshold and markers denoting established, reported "
        "high-confidence and novel high-confidence loci. The inset highlights the 15q25 core locus and "
        "its local association and gene-model context. (B) Integrated evidence atlas of prioritized "
        "non-genome-wide loci, grouping signals into convergent loci, function-rich loci and "
        "prediction-priority loci."
    ),
    57: (
        "Figure 3. Gene-level, pathway-level and candidate-gene convergence after InsightGWAS weighting. "
        "(A) Circular gene-level atlas comparing standard MAGMA, lung eMAGMA, MAGMA plus InsightGWAS and "
        "eMAGMA plus InsightGWAS across the autosomes. Stars indicate method-specific Bonferroni "
        "significance, and the central panel summarizes the signal shift induced by InsightGWAS weighting. "
        "(B) Clustered pathway enrichment atlas for MAGMA plus InsightGWAS, with the adjacent heatmap "
        "showing pathway support across the four gene-level analyses. (C) Integrated evidence matrix for "
        "the highest-priority candidate genes."
    ),
    67: (
        "Figure 4. AlphaGenome circular Manhattan of 139 priority variants across 11 DIFF assay families. "
        "Each concentric ring corresponds to one AlphaGenome scorer: ATAC, DNase, RNA-seq, CAGE, PRO-cap, "
        "ChIP-histone, ChIP-TF, splice-site usage, splice junction, splice site and Hi-C. Dots denote "
        "priority variants at hg38 coordinates, and the radial axis shows -log10(1 - q), where q is the "
        "AlphaGenome DIFF quantile against the ENCODE null. Enlarged labelled points mark top "
        "per-chromosome pleiotropic variants ranked by the number of assay families exceeding q >= 0.99."
    ),
    74: (
        "Figure 5. Nested-zoom circos of allele-specific AlphaGenome REF and ALT tracks for 16 priority "
        "SCLC variants. The outer tracks preserve genome-wide variant context, whereas inner sectors "
        "display allele-resolved ATAC, DNase, RNA-seq and CAGE predictions across variant-centred windows. "
        "Grey areas denote reference-allele predictions, coloured lines denote alternate-allele predictions "
        "and dashed vertical lines mark variant positions. The innermost strips summarize 11-assay DIFF "
        "quantile fingerprints, and the central chord web links variants sharing top-ranked dominant assay "
        "families."
    ),
    82: (
        "Figure 6. Geneformer V2 in-silico knockout perturbation landscape across 36 cTWAS-prioritized "
        "causal genes. Genes are ordered within all-cell effect tiers by mean cosine shift. Parallel "
        "forest columns show all-cell, SCLC-A and SCLC-N mean cosine shift with 95% confidence intervals; "
        "the Cells A/N column reports SCLC-A/SCLC-N cell support counts per gene. Cosine shift is "
        "interpreted as a zero-shot prediction of transcriptomic remodelling rather than a direct "
        "phenotypic outcome."
    ),
}


HEADING_REPLACEMENTS = {
    "Introduction": "1. Introduction",
    "Methods": "2. Materials and Methods",
    "Results": "3. Results",
    "Discussion": "4. Discussion",
    "Study design and summary statistics": "2.1 Study design and summary statistics",
    "Variant processing, genome-build harmonization and meta-analysis": "2.2 Variant processing, genome-build harmonization and meta-analysis",
    "InsightGWAS feature engineering and transfer learning": "2.3 InsightGWAS feature engineering and transfer learning",
    "Benchmarking, inference and high-confidence loci": "2.4 Benchmarking, inference and high-confidence loci",
    "Gene-level, pathway-level and literature-aware prioritization": "2.5 Gene-level, pathway-level and literature-aware prioritization",
    "Causal TWAS with GTEx v8 Lung and Whole-Blood eQTL panels": "2.6 Causal TWAS with GTEx v8 Lung and Whole-Blood eQTL panels",
    "Priority variant selection for AlphaGenome scoring": "2.7 Priority variant selection for AlphaGenome scoring",
    "AlphaGenome variant-effect scoring and full-track extraction": "2.8 AlphaGenome variant-effect scoring and full-track extraction",
    "Geneformer V2 in-silico gene knockout": "2.9 Geneformer V2 in-silico gene knockout",
    "Gene annotation, integration and visualization": "2.10 Gene annotation, integration and visualization",
    "A fixed-effects GWAS meta-analysis confirms 15q25 as the dominant SCLC susceptibility locus": "3.1 Fixed-effects GWAS meta-analysis confirms 15q25 as the dominant SCLC susceptibility locus",
    "InsightGWAS prioritizes subthreshold loci beyond conventional genome-wide significance": "3.2 InsightGWAS prioritizes subthreshold loci beyond genome-wide significance",
    "InsightGWAS weighting expands gene-level and pathway-level discovery": "3.3 InsightGWAS weighting expands gene-level and pathway-level discovery",
    "cTWAS nominates 61 causal genes across GTEx Lung and Whole-Blood contexts": "3.4 cTWAS nominates 61 causal genes across GTEx Lung and Whole-Blood contexts",
    "AlphaGenome identifies multi-assay regulatory pleiotropy among 139 priority variants": "3.5 AlphaGenome identifies multi-assay regulatory pleiotropy among 139 priority variants",
    "Allele-specific AlphaGenome tracks pinpoint regulatory consequences at top variants": "3.6 Allele-specific AlphaGenome tracks pinpoint regulatory consequences at top variants",
    "Geneformer V2 for single-cell  model  in silico perturbation predicts for SCLC risk genes": "3.7 Geneformer V2 in-silico perturbation prioritizes SCLC risk genes",
    "Integrated prioritization defines a high-confidence SCLC candidate map": "3.8 Integrated prioritization defines a high-confidence SCLC candidate map",
}


def set_paragraph_text(paragraph, text: str) -> None:
    paragraph.text = text
    for run in paragraph.runs:
        run.font.name = BODY_FONT
        run._element.rPr.rFonts.set(qn("w:eastAsia"), BODY_FONT)
        run.font.size = Pt(BODY_SIZE)


def set_style_defaults(doc: Document) -> None:
    for style_name in ["Normal", "Heading 1", "Heading 2", "Figure Caption"]:
        if style_name not in [s.name for s in doc.styles]:
            continue
        style = doc.styles[style_name]
        style.font.name = BODY_FONT
        style._element.rPr.rFonts.set(qn("w:eastAsia"), BODY_FONT)
        style.font.size = Pt(BODY_SIZE)
    for paragraph in doc.paragraphs:
        paragraph_format = paragraph.paragraph_format
        paragraph_format.line_spacing_rule = WD_LINE_SPACING.DOUBLE
        paragraph_format.space_after = Pt(0)
        paragraph_format.space_before = Pt(0)
        for run in paragraph.runs:
            run.font.name = BODY_FONT
            if run._element.rPr is not None:
                run._element.rPr.rFonts.set(qn("w:eastAsia"), BODY_FONT)
            run.font.size = Pt(BODY_SIZE)


def add_line_numbers(section) -> None:
    sect_pr = section._sectPr
    for old in sect_pr.findall(qn("w:lnNumType")):
        sect_pr.remove(old)
    ln = OxmlElement("w:lnNumType")
    ln.set(qn("w:countBy"), "1")
    ln.set(qn("w:restart"), "continuous")
    sect_pr.append(ln)


def add_page_number(paragraph) -> None:
    paragraph.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = paragraph.add_run()
    fld_begin = OxmlElement("w:fldChar")
    fld_begin.set(qn("w:fldCharType"), "begin")
    instr = OxmlElement("w:instrText")
    instr.set(qn("xml:space"), "preserve")
    instr.text = " PAGE "
    fld_sep = OxmlElement("w:fldChar")
    fld_sep.set(qn("w:fldCharType"), "separate")
    text = OxmlElement("w:t")
    text.text = "1"
    fld_end = OxmlElement("w:fldChar")
    fld_end.set(qn("w:fldCharType"), "end")
    run._r.append(fld_begin)
    run._r.append(instr)
    run._r.append(fld_sep)
    run._r.append(text)
    run._r.append(fld_end)


def ensure_document_layout(doc: Document) -> None:
    for section in doc.sections:
        section.top_margin = Inches(1)
        section.bottom_margin = Inches(1)
        section.left_margin = Inches(1)
        section.right_margin = Inches(1)
        add_line_numbers(section)
        footer = section.footer
        p = footer.paragraphs[0]
        p.clear()
        add_page_number(p)


def insert_before(paragraph, text: str, style: str = "Normal"):
    p = paragraph.insert_paragraph_before(text)
    p.style = style
    p.paragraph_format.line_spacing_rule = WD_LINE_SPACING.DOUBLE
    for run in p.runs:
        run.font.name = BODY_FONT
        run.font.size = Pt(BODY_SIZE)
        if run._element.rPr is not None:
            run._element.rPr.rFonts.set(qn("w:eastAsia"), BODY_FONT)
    return p


def find_paragraph(doc: Document, text: str):
    for p in doc.paragraphs:
        if p.text.strip() == text:
            return p
    return None


def word_count(doc: Document) -> int:
    skip_after = False
    words = []
    skip_exact = {"Article", "[Authors]", "[Affiliations]", "[Correspondence: name@email.edu]"}
    for p in doc.paragraphs:
        t = p.text.strip()
        if t == "References":
            skip_after = True
        if skip_after:
            continue
        if t in skip_exact or t.startswith("Running head:") or t.startswith("Word count:"):
            continue
        if t.startswith("[") and t.endswith("]"):
            continue
        words.extend(re.findall(r"[A-Za-z0-9]+(?:[-'][A-Za-z0-9]+)?", t))
    return len(words)


def main() -> None:
    if not SOURCE.exists():
        raise FileNotFoundError(SOURCE)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    shutil.copy2(SOURCE, BACKUP)
    shutil.copy2(SOURCE, PRE_ZOTERO)

    doc = Document(str(PRE_ZOTERO))
    paras = doc.paragraphs

    set_paragraph_text(paras[0], "Deep learning-guided variant interpretation maps inherited small-cell lung cancer risk")
    for idx, text in ABSTRACT.items():
        set_paragraph_text(paras[idx], text)
    for group in [INTRO, METHODS, RESULTS, DISCUSSION, CAPTIONS]:
        for idx, text in group.items():
            set_paragraph_text(paras[idx], text)

    for p in doc.paragraphs:
        stripped = p.text.strip()
        if stripped in HEADING_REPLACEMENTS:
            set_paragraph_text(p, HEADING_REPLACEMENTS[stripped])
        if p.style.name in {"Heading 1", "Heading 2"}:
            for run in p.runs:
                run.bold = True

    abstract = find_paragraph(doc, "Abstract")
    if abstract is not None:
        insert_before(abstract, "Running head: Deep learning SCLC variant interpretation")
        insert_before(abstract, "Word count: 0")

    data_heading = find_paragraph(doc, "Data availability")
    if data_heading is not None:
        insert_before(data_heading, "5. Conclusions", "Heading 1")
        insert_before(
            data_heading,
            "Inherited SCLC risk is dominated by 15q25 but contains additional subthreshold signals that "
            "can be prioritized into candidate genes, regulatory variants and cell-state perturbation "
            "hypotheses. The resulting map should guide functional validation of CDK7, TICRR, RACGAP1, "
            "SF3B3, MTHFD2, SUFU, POGLUT1 and related candidates in experimental SCLC models, rather than "
            "being interpreted as direct evidence of phenotype, clinical risk prediction or therapeutic "
            "efficacy.",
        )
        insert_before(data_heading, "Declarations", "Heading 1")
        set_paragraph_text(data_heading, "Data availability")
        data_heading.style = "Heading 2"

    replacements = {
        "Code availability": "Code availability",
        "Acknowledgements": "Acknowledgements",
        "Author contributions": "Author contributions",
        "Competing interests": "Competing interests",
    }
    for p in doc.paragraphs:
        if p.text.strip() in replacements:
            p.style = "Heading 2"

    body_rewrites = {
        "All summary statistics and public reference datasets used in this study are described in the Methods. Processed variant-level prioritization tables, cTWAS posterior summaries, AlphaGenome scoring outputs and Geneformer perturbation summaries will be made available upon publication or through an appropriate public repository. [Repository accession to be added before submission.]":
            "All summary statistics and public reference datasets used in this study are described in the Methods. Processed variant-level prioritization tables, cTWAS posterior summaries, AlphaGenome scoring outputs and Geneformer perturbation summaries will be deposited in an appropriate public repository before publication; accession details will be provided in the final version.",
        "Analysis scripts for GWAS harmonization, InsightGWAS prioritization, gene-level analyses, cTWAS processing, AlphaGenome scoring and Geneformer perturbation visualization will be made available upon publication. [Repository URL to be added before submission.]":
            "Analysis scripts for GWAS harmonization, InsightGWAS prioritization, gene-level analyses, cTWAS processing, AlphaGenome scoring and Geneformer perturbation visualization will be made available in a public repository at publication.",
        "[Acknowledgements to be completed.]":
            "Acknowledgements will be completed before submission.",
        "[Author contributions to be completed according to journal requirements.]":
            "Author contributions will be completed according to journal requirements before submission.",
        "The authors declare no competing interests. [Please confirm before submission.]":
            "The authors declare no competing interests.",
    }
    for p in doc.paragraphs:
        if p.text.strip() in body_rewrites:
            set_paragraph_text(p, body_rewrites[p.text.strip()])

    ensure_document_layout(doc)
    set_style_defaults(doc)

    wc = word_count(doc)
    for p in doc.paragraphs:
        if p.text.startswith("Word count:"):
            set_paragraph_text(p, f"Word count: {wc:,}")
            break

    doc.save(str(PRE_ZOTERO))
    print(PRE_ZOTERO)


if __name__ == "__main__":
    main()
