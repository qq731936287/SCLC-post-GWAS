

from pathlib import Path



from docx import Document

from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK

from docx.oxml import OxmlElement

from docx.oxml.ns import qn

from docx.shared import Pt





BASE = Path("/Volumes/Lenovo K122/SCLC")

FIGURES = BASE / "figures"





METHODS_TEXT = {

    "Study design and summary statistics": (

        "We conducted an integrated common-variant analysis of small-cell lung "

        "cancer using two genome-wide association summary-statistics datasets "

        "that together comprised 3,573 cases and 400,193 controls. A third "

        "public summary-statistics dataset was evaluated only for sample-overlap "

        "diagnostics and was excluded from downstream association analyses after "

        "strong concordance with one of the primary studies. All analyses were "

        "performed on the GRCh38 reference build."

    ),

    "Variant processing, genome-build harmonization, and meta-analysis": (

        "Summary statistics were parsed from compressed variant call format or "

        "tab-delimited files and standardized to a common representation with "

        "chromosome, position, rs identifier, effect allele, non-effect allele, "

        "effect estimate, standard error, P value, allele frequency, and sample "

        "size fields. Variants from the legacy dataset were lifted from GRCh37 "

        "to GRCh38 with a chain-based liftOver procedure. Quality control removed "

        "variants with minor-allele frequency below 0.01, palindromic variants "

        "with ambiguous allele frequency between 0.4 and 0.6, non-SNP variants, "

        "duplicates, and records with invalid statistics. Sample overlap between "

        "the excluded dataset and the discovery dataset was assessed by matching "

        "shared loci, harmonizing alleles, and correlating study-specific Z "

        "scores. Cross-study harmonization for the two retained datasets was "

        "performed at shared genomic loci after direct and strand-flipped allele "

        "matching. Fixed-effects inverse-variance-weighted meta-analysis was then "

        "applied to all harmonized shared variants, and study-specific variants "

        "were retained as single-study observations. Heterogeneity was summarized "

        "with Cochran's Q, heterogeneity P values, and I2. Genome-wide "

        "significance was defined as P < 5 x 10^-8 and suggestive association as "

        "P < 1 x 10^-5."

    ),

    "InsightGWAS feature engineering and transfer learning": (

        "To prioritize biologically plausible subthreshold variants, we "

        "implemented InsightGWAS as a transfer-learning transformer framework. "

        "The model was pretrained on non-small-cell lung cancer summary "

        "statistics and then fine-tuned on SCLC, thereby leveraging cross-cancer "

        "representation learning while preserving disease-specific adaptation. "

        "Each variant was represented by 21 features spanning genomic position, "

        "association statistics, allele frequency, sample size, quantitative "

        "trait loci annotations, bulk and lung-specific eQTL annotations, open "

        "chromatin annotations, transcription-factor and conservation features, "

        "segmental duplication, prior GWAS annotation, and local LD score. "

        "Positive labels were assigned to genome-wide significant variants in the "

        "target trait, and when the number of positives was sparse, suggestive "

        "signals were allowed to augment the positive class during SCLC "

        "fine-tuning. Variants with P > 0.05 were used as negatives, and an "

        "intermediate gray zone was excluded from supervised training. Negative "

        "examples were downsampled to a maximum 10:1 ratio relative to positives. "

        "The neural network mapped the 21-dimensional feature vector to a "

        "20-dimensional latent space, followed by a two-layer transformer encoder "

        "with four attention heads and a feed-forward width of 64. The model was "

        "trained with binary cross-entropy loss and Adam optimization. "

        "Pretraining was run for 30 epochs at a learning rate of 0.001, and "

        "fine-tuning was run for 100 epochs at a learning rate of 0.0001. A "

        "matched no-transfer transformer was trained on SCLC alone for 100 "

        "epochs at a learning rate of 0.001. All training and evaluation splits "

        "used an 80:20 partition with random seed 42."

    ),

    "Benchmarking, inference, and definition of high-confidence candidate loci": (

        "The transfer-learning model was benchmarked against logistic "

        "regression, ridge classification, multilayer perceptron, XGBoost, and "

        "a transformer trained without pretraining. Performance was evaluated on "

        "the held-out SCLC validation set using area under the receiver operating "

        "characteristic curve. The fine-tuned model was then applied to the full "

        "SCLC inference set to generate variant-level InsightGWAS probabilities. "

        "High-confidence variants were defined as those with InsightGWAS "

        "probability of at least 0.99. High-confidence non-genome-wide loci were "

        "defined as variants with InsightGWAS probability of at least 0.99 and "

        "meta-analysis P value greater than or equal to 5 x 10^-8. Candidate "

        "loci were grouped by PLINK2 LD clumping where possible, with a "

        "distance-based 500-kb fallback procedure when reference-based clumping "

        "was unavailable."

    ),

    "Gene-level, pathway-level, and literature-aware prioritization": (

        "Gene-level association analyses were performed with four complementary "

        "frameworks: standard MAGMA, lung-specific eMAGMA, MAGMA with "

        "InsightGWAS weighting, and eMAGMA with InsightGWAS weighting. For the "

        "weighted analyses, the original gene-level Z statistic was reweighted as "

        "Z_weighted = Z_original x sqrt(w), where w denotes the variant-level "

        "InsightGWAS probability. Bonferroni thresholds were defined according to "

        "the number of genes tested within each analysis framework. Gene-set "

        "analysis was carried out on 16,809 pathway annotations, and false "

        "discovery rate correction was applied across tested pathways. To "

        "contextualize novelty, all Bonferroni-significant genes across the four "

        "gene-level frameworks were manually curated through PubMed title and "

        "abstract review and classified as having direct SCLC paper support, "

        "subtype-inclusive SCLC paper support, non-SCLC lung-cancer-only "

        "support, or no direct SCLC paper support. Integrated candidate ranking "

        "combined association strength, InsightGWAS prioritization, gene-level "

        "significance, pathway membership, and prior-study support."

    ),

}





RESULTS_TEXT = {

    "Fixed-effects meta-analysis identified a strongly concentrated SCLC susceptibility landscape": (

        "After genome-build harmonization and variant-level quality control, the "

        "meta-analysis retained 9,266,091 autosomal variants, including 6,563,535 "

        "shared variants analyzed in a two-study fixed-effects framework. Sample "

        "overlap diagnostics showed near-complete concordance between the "

        "candidate third dataset and one of the retained discovery datasets, with "

        "a Pearson correlation of 0.9334 across matched Z scores, and that "

        "dataset was therefore excluded. The final meta-analysis yielded 272 "

        "genome-wide significant variants and 927 suggestive variants, with "

        "modest overall inflation consistent with a highly polygenic signal "

        "architecture (lambda_GC = 1.1513). The association landscape was "

        "dominated by 15q25, where the lead signal was rs55853698 near CHRNA5 "

        "(P = 1.07 x 10^-25). Most genome-wide significant variants localized to "

        "the nicotinic acetylcholine receptor region encompassing CHRNA5, "

        "CHRNA3, CHRNB4, IREB2, HYKK, and PSMA4, with smaller additional signals "

        "observed near ALDH1A2 and at a chromosome 16 locus represented by "

        "C16orf82."

    ),

    "Transfer learning expanded variant prioritization beyond conventional significance": (

        "The transfer-learning InsightGWAS model achieved a validation AUC of "

        "0.9965, exceeding the same transformer architecture trained without "

        "pretraining. Genome-wide scoring of the SCLC inference set highlighted a "

        "broad tail of high-confidence, non-genome-wide candidates that were not "

        "captured by conventional P value thresholds alone. Among deduplicated "

        "and clumped loci, the highest-ranked non-genome-wide candidates included "

        "signals near RP11-847H18.3, MUC2, RYR3, STXBP6, LRFN5, CAPZA3, and "

        "LINC00540. This pattern indicated that the model was not merely "

        "recapitulating the strongest meta-analysis peaks, but was prioritizing a "

        "wider set of biologically plausible subthreshold loci across the "

        "genome."

    ),

    "InsightGWAS markedly increased gene-level discovery": (

        "At the gene level, standard MAGMA identified 7 Bonferroni-significant "

        "genes, 4 of which had direct precedent in the SCLC literature. In "

        "contrast, MAGMA plus InsightGWAS identified 40 Bonferroni-significant "

        "genes, including 6 genes with prior SCLC precedent and 34 putatively "

        "novel genes. Relative to standard MAGMA, the augmented analysis recovered "

        "33 additional significant genes, 31 of which had no direct precedent in "

        "the SCLC literature. Lung eMAGMA identified 13 significant genes, "

        "including 3 with prior SCLC precedent, whereas eMAGMA plus InsightGWAS "

        "identified 16 significant genes, including 13 putatively novel genes. "

        "All 3 genes gained beyond lung eMAGMA lacked direct precedent in prior "

        "SCLC reports. Four genes were significant across all four gene-level "

        "frameworks, namely CHRNA5, CHRNA3, IREB2, and TMA16, while additional "

        "signals emerged in the major histocompatibility complex and in "

        "non-15q25 loci such as FAM167A, SLC39A11, NPAS3, and AKAP6."

    ),

    "Pathway analysis and integrated evidence ranking highlighted biologically coherent candidates": (

        "Gene-set testing showed that the strongest enrichment signal was "

        "WP_NICOTINE_EFFECT_ON_DOPAMINERGIC_NEURONS, which reached pathway-level "

        "significance in the MAGMA plus InsightGWAS analysis (P = 6.41 x 10^-7, "

        "FDR = 0.0108). Additional top-ranking pathways converged on cholinergic "

        "signaling, calcium-permeable nicotinic receptor activity, and "

        "endoplasmic-reticulum-related processes. Integrated evidence scoring "

        "prioritized a compact set of candidate genes with support across variant, "

        "gene, and pathway levels. The highest-ranked candidates were CHRNA5, "

        "CHRNA3, IREB2, PSMA4, HYKK, CHRNB4, TMA16, and ADAMTS7, while an "

        "additional tier of multi-layer supported or InsightGWAS-priority genes "

        "provided a structured set of targets for downstream validation."

    ),

    "Cross-trait heritability analyses supported a strong shared basis with non-small-cell lung cancer": (

        "Linkage disequilibrium score regression supported substantial SNP-based "

        "heritability for SCLC on the observed scale (h2_obs = 0.2081) and a "

        "strong positive genetic correlation with non-small-cell lung cancer "

        "(r_g = 0.7983, SE = 0.0447, P = 3.44 x 10^-71). Together, these results "

        "support the use of cross-cancer transfer learning as a biologically "

        "informative strategy for SCLC gene discovery."

    ),

}





def set_run_font(run, name="Times New Roman", size=12, bold=False, italic=False):

    run.font.name = name

    run._element.rPr.rFonts.set(qn("w:eastAsia"), name)

    run.font.size = Pt(size)

    run.font.bold = bold

    run.font.italic = italic





def set_paragraph_format(paragraph, space_after=6, space_before=0, line=1.5):

    fmt = paragraph.paragraph_format

    fmt.space_after = Pt(space_after)

    fmt.space_before = Pt(space_before)

    fmt.line_spacing = line





def add_heading(document, text, level=1):

    p = document.add_paragraph()

    run = p.add_run(text)

    set_run_font(run, size=15 if level == 1 else 12, bold=True)

    set_paragraph_format(p, space_after=4 if level == 1 else 2, space_before=8 if level == 1 else 4, line=1.15)

    return p





def add_body_paragraph(document, text):

    p = document.add_paragraph()

    run = p.add_run(text)

    set_run_font(run, size=12)

    set_paragraph_format(p, space_after=6, line=1.5)

    return p





def add_page_number(section):

    footer = section.footer

    p = footer.paragraphs[0]

    p.alignment = WD_ALIGN_PARAGRAPH.CENTER

    run = p.add_run()

    fld = OxmlElement("w:fldSimple")

    fld.set(qn("w:instr"), "PAGE")

    run._r.append(fld)

    set_run_font(run, size=10)





def build_document():

    doc = Document()

    section = doc.sections[0]

    section.top_margin = Pt(72)

    section.bottom_margin = Pt(72)

    section.left_margin = Pt(72)

    section.right_margin = Pt(72)

    add_page_number(section)



    title = doc.add_paragraph()

    title.alignment = WD_ALIGN_PARAGRAPH.CENTER

    run = title.add_run("Methods and Results")

    set_run_font(run, size=16, bold=True)

    set_paragraph_format(title, space_after=10, line=1.0)



    add_heading(doc, "Methods", level=1)

    for subtitle, text in METHODS_TEXT.items():

        add_heading(doc, subtitle, level=2)

        add_body_paragraph(doc, text)



    page_break = doc.add_paragraph()

    page_break.add_run().add_break(WD_BREAK.PAGE)



    add_heading(doc, "Results", level=1)

    for subtitle, text in RESULTS_TEXT.items():

        add_heading(doc, subtitle, level=2)

        add_body_paragraph(doc, text)



    return doc





def main():

    out_docx = FIGURES / "Methods_Results.docx"

    out_txt = FIGURES / "Methods_Results.txt"



    doc = build_document()

    doc.save(out_docx)



    text_lines = ["Methods", ""]

    for subtitle, text in METHODS_TEXT.items():

        text_lines.extend([subtitle, text, ""])

    text_lines.extend(["Results", ""])

    for subtitle, text in RESULTS_TEXT.items():

        text_lines.extend([subtitle, text, ""])

    out_txt.write_text("\n".join(text_lines), encoding="utf-8")



    print(f"Saved {out_docx}")

    print(f"Saved {out_txt}")





if __name__ == "__main__":

    main()
