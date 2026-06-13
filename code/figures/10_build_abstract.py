

from pathlib import Path



import pandas as pd

from docx import Document

from docx.enum.text import WD_LINE_SPACING

from docx.oxml.ns import qn

from docx.shared import Pt





BASE = Path("/Volumes/Lenovo K122/SCLC/figures")





def load_literature_counts():

    df = pd.read_csv(BASE / "literature_gene_curation_summary.tsv", sep="\t")

    rows = {row["Method"]: row for _, row in df.iterrows()}

    return {

        "std_total": int(rows["Standard MAGMA"]["Bonferroni-significant Genes"]),

        "std_prior": int(rows["Standard MAGMA"]["Genes with Prior SCLC Paper Support"]),

        "std_novel": int(rows["Standard MAGMA"]["Genes without Prior SCLC Paper Support"]),

        "em_total": int(rows["Lung eMAGMA"]["Bonferroni-significant Genes"]),

        "em_prior": int(rows["Lung eMAGMA"]["Genes with Prior SCLC Paper Support"]),

        "em_novel": int(rows["Lung eMAGMA"]["Genes without Prior SCLC Paper Support"]),

        "ig_total": int(rows["MAGMA + InsightGWAS"]["Bonferroni-significant Genes"]),

        "ig_prior": int(rows["MAGMA + InsightGWAS"]["Genes with Prior SCLC Paper Support"]),

        "ig_novel": int(rows["MAGMA + InsightGWAS"]["Genes without Prior SCLC Paper Support"]),

        "ig_added": int(rows["MAGMA + InsightGWAS"]["Added Genes versus Baseline"]),

        "ig_added_prior": int(rows["MAGMA + InsightGWAS"]["Added Genes with Prior SCLC Paper Support"]),

        "ig_added_novel": int(rows["MAGMA + InsightGWAS"]["Added Genes without Prior SCLC Paper Support"]),

        "eig_total": int(rows["eMAGMA + InsightGWAS"]["Bonferroni-significant Genes"]),

        "eig_prior": int(rows["eMAGMA + InsightGWAS"]["Genes with Prior SCLC Paper Support"]),

        "eig_novel": int(rows["eMAGMA + InsightGWAS"]["Genes without Prior SCLC Paper Support"]),

        "eig_added": int(rows["eMAGMA + InsightGWAS"]["Added Genes versus Baseline"]),

        "eig_added_prior": int(rows["eMAGMA + InsightGWAS"]["Added Genes with Prior SCLC Paper Support"]),

        "eig_added_novel": int(rows["eMAGMA + InsightGWAS"]["Added Genes without Prior SCLC Paper Support"]),

    }





def set_font(run, *, bold=False, italic=False, size=11):

    run.font.name = "Times New Roman"

    run._element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")

    run.font.size = Pt(size)

    run.bold = bold

    run.italic = italic





def add_paragraph(doc, label, text):

    p = doc.add_paragraph()

    fmt = p.paragraph_format

    fmt.line_spacing_rule = WD_LINE_SPACING.ONE_POINT_FIVE

    r1 = p.add_run(label)

    set_font(r1, bold=True, size=11)

    r2 = p.add_run(text)

    set_font(r2, size=11)

    return p





def main():

    abstract = [

        (

            "Background. ",

            "Small-cell lung cancer remains one of the least genetically resolved smoking-related cancers, and it remains unclear how much biologically informative signal lies beyond conventional genome-wide significance. We aimed to define the common-variant architecture of SCLC and to test whether transfer-learning-based prioritization could extend discovery beyond the dominant susceptibility locus."

        ),

        (

            "Methods. ",

            "We performed a fixed-effects meta-analysis of two genome-wide association datasets comprising 3,573 cases and 400,193 controls, yielding 9,266,091 variants after quality control and exclusion of an overlapping third dataset. We then implemented InsightGWAS, a transfer-learning transformer framework pretrained on non-small-cell lung cancer and fine-tuned on SCLC, to learn cross-cancer variant representations and generate variant-level prioritization scores. These scores were integrated with standard MAGMA and lung eMAGMA to augment gene-level discovery."

        ),

        (

            "Results. ",

            "We identified 272 genome-wide significant variants and 927 suggestive variants, with the strongest association at rs55853698 near CHRNA5 at 15q25 (P = 1.07 x 10^-25). The 15q25 nicotinic receptor region dominated the signal landscape, but InsightGWAS also prioritized a broader set of high-confidence non-genome-wide signals. After InsightGWAS augmentation, standard MAGMA increased from 7 to 40 Bonferroni-significant genes, including 6 genes with prior SCLC precedent and 34 putatively novel genes. At the lung-specific level, InsightGWAS-augmented eMAGMA identified 16 significant genes, including 13 putatively novel genes."

        ),

        (

            "Interpretation. ",

            "These findings indicate that the inherited architecture of SCLC is anchored by the 15q25 nicotinic receptor region but extends into a broader set of subthreshold loci and genes that becomes visible after transfer-learning-based prioritization. Integrating cross-cancer representation learning with gene-level association analysis offers a practical framework for separating established SCLC signals from a larger set of biologically credible candidates for downstream validation."

        ),

    ]



    doc = Document()

    title = doc.add_paragraph()

    title_fmt = title.paragraph_format

    title_fmt.line_spacing_rule = WD_LINE_SPACING.ONE_POINT_FIVE

    title_run = title.add_run("Abstract")

    set_font(title_run, bold=True, size=12)



    for label, text in abstract:

        add_paragraph(doc, label, text)



    out_docx = BASE / "Abstract.docx"

    out_txt = BASE / "Abstract.txt"

    doc.save(out_docx)

    out_txt.write_text("\n\n".join(f"{label}{text}" for label, text in abstract))





if __name__ == "__main__":

    main()
