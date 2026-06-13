# SCLC Post-GWAS Manuscript Style Guide

This project-specific guide supersedes the generic FAERS-oriented guide for
the SCLC post-GWAS manuscript. It was distilled from local high-level
post-GWAS papers in `/Volumes/Lenovo K122/targer_papers/papers/post_gwas`,
especially Nature, Nature Genetics, Nature Communications and Cell Genomics
papers using GWAS, fine-mapping, TWAS, variant-to-gene mapping, single-cell
QTLs and functional prioritization.

Scope note:

- This guide is specific to SCLC post-GWAS manuscripts.
- When it is borrowed by another project, inherit only the transferable
  submission-facing rules unless the target manuscript is also a post-GWAS
  paper.
- Do not mechanically impose SCLC- or post-GWAS-specific Discussion
  architecture on FAERS, epidemiology, clinical or other non-post-GWAS
  manuscripts.

## 1. Global Positioning

- The manuscript should read as a post-GWAS biological-prioritization paper,
  not as a software paper.
- The central contribution is an interpretable, testable candidate map for
  SCLC inherited risk.
- The title should foreground deep-learning-assisted variant interpretation,
  not only generic post-GWAS integration.
- Do not claim mechanism from prediction. Claim mechanism only where direct
  functional experiments support it.
- Treat all model outputs as prioritization evidence.
- Keep the tone close to Nature Genetics Discussion style: concrete, cautious,
  evidence-weighted and free of hype.

## 2. Required Claim Vocabulary

Use:

- `nominated`
- `prioritized`
- `supported`
- `was consistent with`
- `suggested`
- `provided hypotheses`
- `candidate causal gene`
- `putative regulatory effect`
- `functional follow-up`

Avoid unless experimentally demonstrated:

- `proved`
- `validated`
- `driver`
- `mechanism revealed`
- `true causal gene`
- `confirmed causal variant`
- `clinical utility`
- `therapeutic target`

## 3. Discussion Architecture

The Discussion must be result- and literature-facing. Paragraph topics should
be biological findings, disease context or interpretation boundaries, not
method names. A reader should be able to remove the method names and still
understand what was learned about SCLC.

The Discussion must follow this order:

1. Opening synthesis: the main result in disease-genetics terms and how it
   changes the interpretation of SCLC inherited risk.
2. Literature comparison for 15q25: compare the lead result with prior lung
   cancer and SCLC-relevant GWAS literature.
3. Literature comparison for biology beyond 15q25: compare pathway and gene
   themes with SCLC somatic taxonomy, subtype biology and lung-cancer
   functional-genomics literature.
4. Candidate gene interpretation: discuss the strongest gene themes and anchor
   only a few genes to prior experimental literature.
5. Regulatory-variant interpretation: compare non-coding/regulatory findings
   with prior post-GWAS functional variant literature.
6. Cell-state interpretation: discuss SCLC-A/SCLC-N and single-cell context in
   relation to SCLC subtype and single-cell genetics literature.
7. Limitations: sample size, ancestry/replication, model probabilities,
   normal-tissue eQTLs, unassayed contexts, computational predictions and
   SCLC-A/SCLC-N cell-number asymmetry.
8. Closing: candidate map for functional follow-up.

Hard rule: do not make "InsightGWAS", "cTWAS", "AlphaGenome" or "Geneformer"
the topic sentence of more than one paragraph in total. Method names should
support biological interpretation, not organize the Discussion.

Every non-limitations paragraph should contain all three elements:

- A result from this study.
- A comparison with prior literature.
- A sentence stating how the result extends, agrees with or differs from that
  literature.

Bad pattern:

- `cTWAS provided a stronger gene-level refinement...`
- `AlphaGenome added a complementary variant-level view...`

Good pattern:

- `The candidate genes shifted the interpretation of SCLC inherited risk from a
  single nicotinic-receptor locus toward transcriptional dependency,
  replication stress and developmental signalling. This is consistent with
  somatic SCLC studies that emphasize transcription-factor programs and
  plastic cell states, but it extends that literature by nominating inherited
  risk genes for functional testing.`

## 4. Post-GWAS Evidence Ladder

Interpret evidence in this sequence:

- GWAS association: statistical anchor.
- InsightGWAS: annotation-informed prioritization of subthreshold variants.
- MAGMA/eMAGMA: aggregation into gene-level and pathway-level signal.
- cTWAS: posterior evidence for candidate causal genes after accounting for
  local genetic confounding.
- AlphaGenome: allele-specific regulatory-effect prediction.
- Geneformer: single-cell representation-level perturbation prediction.
- Literature/known biology: biological plausibility.
- Wet-lab validation: the only acceptable basis for mechanistic proof.

In the Discussion, this ladder should be compressed into interpretation. Do not
write one paragraph per method unless the manuscript is a methods paper.

## 5. Method-Specific Language

InsightGWAS:

- Say `prioritization probability`, not `association probability`.
- Say `high-confidence prioritized variants`, not `new significant loci`.
- Cite the published method the first time it is introduced in the
  Introduction or Methods.
- Treat the method as an adapted published strategy, not as an internal
  project label or a manuscript topic in its own right.

cTWAS:

- Say `candidate causal genes with PIP > threshold`.
- Mention that PIP depends on the tissue and eQTL reference panel.
- Do not describe cTWAS as proving causality.

AlphaGenome:

- Say `predicted regulatory effects` or `sequence-dependent regulatory
  hypotheses`.
- Do not write that AlphaGenome `validated` regulatory effects.

Geneformer:

- Say `zero-shot transcriptomic perturbation prediction`.
- Define cosine shift as representation-level remodelling.
- State explicitly that cosine shift is not a phenotype, viability effect or
  clinical outcome.

## 6. Gene And Pathway Interpretation

- Avoid long catalogues of genes.
- Use two to four biological themes.
- For each theme, include one or two anchor genes and the specific evidence
  layer supporting them.
- Do not overinterpret single-gene findings without external evidence.
- Candidate genes with no known SCLC literature should be framed as
  hypotheses for functional validation.
- Discuss candidate genes against existing disease biology: SCLC subtype
  programs, transcriptional addiction, proliferation/replication stress,
  RNA processing, metabolism and developmental signalling.
- State whether each finding confirms known biology, extends known biology, or
  identifies a less-established hypothesis.

## 7. Limitations Template

A strong limitations paragraph should include:

- Limited SCLC GWAS case counts and the need for larger independent cohorts.
- Ancestry and external validation constraints if applicable.
- InsightGWAS probabilities are not GWAS P values.
- cTWAS depends on GTEx Lung and Whole-Blood panels and may miss SCLC-specific
  tumour or cell-of-origin regulatory contexts.
- AlphaGenome and Geneformer are computational predictions.
- Single-cell perturbation results are affected by the RU1215 cell composition,
  especially SCLC-A/SCLC-N imbalance.
- Functional validation should include reporter assays, base editing,
  CRISPR perturbation and tumour-model experiments where feasible.

## 8. References And Zotero

- All manuscript citations must be Word-native Zotero fields.
- Do not name non-public, course-only, local, proprietary, or
  unpublished helper tools in the Abstract, Methods, Results, figure
  legends, supplementary table legends, cover letter, or package README
  as if they were reproducible scientific software. If an internal tool
  contributed to preprocessing, rewrite the manuscript method in terms of
  public data sources, citable software/databases, versioned parameters
  and reproducible project scripts. Internal logs may retain private tool
  names for provenance; submission-facing text must not depend on them.
- The final DOCX must contain:
  - `ZOTERO_ITEM CSL_CITATION` for every in-text citation.
  - exactly one `ZOTERO_BIBL`.
  - one `ZOTERO_PREF_1` in `word/settings.xml`.
  - balanced field begin/separate/end counts.
- Bibliography entries must be ordered by first appearance in the text.
- Do not leave plain-text bracketed citations in the final DOCX.

## 9. Submission-Facing Wording Discipline

- Do not use internal project names, workspace names, directory names,
  temporary figure names, or unpublished pipeline labels in submission-facing
  prose.
- Do not leave phenotype shorthand unexplained. If an internal phenotype label
  such as `HIPKNEE` appears in data files, define it once in prose as
  `combined hip/knee osteoarthritis` and then prefer the natural-language
  phenotype name.
- Translate analysis-inventory labels into publication language. Avoid
  expressions such as `top-500`, `top-200`, `W1/W2/W5`, `chr12-cluster
  signature`, `final bundle`, `submission-capable`, `manuscript-grade`,
  `project workflow` and similar report-style phrasing unless they are part of
  a public method name.
- Avoid ranking-heavy internal phrasing unless the ranking itself is the
  scientific result. Prefer `including`, `among`, `showed support`,
  `remained significant` or `was retained` over `top`, `best`, `strongest`,
  `final`, or `winner`.
- When pathway-level signal is diffuse, say so directly. Do not force a
  manuscript sentence around the numerically highest pathway if the biological
  interpretation is weak.
- If a source trait is used only for transfer learning or representation
  learning, state that boundary explicitly and do not write the source trait as
  if it were part of the main disease biology.

## 10. Methods And Results Completeness

- The Methods and Results must expose the full analysis chain actually used in
  the paper, not only the headline result.
- For post-GWAS papers, this usually means explicitly covering:
  phenotype anchoring, summary-statistic harmonization, heritability or QC
  screening when relevant, the prioritization model, locus/gene/pathway
  refinement, single-cell or tissue-context analysis, and functional follow-up.
- If a major analysis layer appears in a figure or supplementary table, it
  should usually appear in the main-text Methods and Results unless it is truly
  peripheral.
- Results paragraphs should report the key quantitative takeaway for each layer
  while keeping the prose biologically oriented.
- Methods paragraphs should explain why each layer was used, what it was meant
  to resolve, and what inferential boundary it does not cross.

## 11. Manuscript Formatting Lock

- Use no more than five keywords.
- Scientific notation must use true Word superscript for exponents. Write
  `P = 1.07 x 10` followed by a superscript `-25`; do not leave caret notation
  such as `10^-25` in the final DOCX.
- Human gene symbols in the manuscript body and figure legends must be italic:
  examples include CHRNA5, CHRNA3, CHRNB4, IREB2, CDK7, TICRR, RACGAP1, SF3B3,
  MTHFD2, SUFU and POGLUT1.
- Do not italicize method names, assay names, software names, reference titles
  or common abbreviations such as GWAS, SCLC, cTWAS, MAGMA, AlphaGenome and
  Geneformer.
- The submission-facing manuscript body should use black text unless a journal
  template explicitly requires another color.
- Do not use decorative horizontal rules, vertical rules, dashboard-style
  metadata blocks, or pipe-separated front-page strings such as
  `Original Article | Abstract words | Figures`.
- If author and affiliation information are available, place them plainly under
  the title on the manuscript first page unless the target journal explicitly
  requires a separate title page only.
- If a separate title page is generated, it should remain plain and journal-like:
  black title text, no ornamental rules, no pipe separators and no faux-template
  layout.
- If a `Manuscript_with_Figures.docx` reading version is produced, embedded
  figures must be complete and must follow ascending first-citation order.
  Do not allow the reading version to show `Figure 5` before `Figure 1` unless
  the manuscript itself has been intentionally renumbered to that order.
- A figure-embedded reading version must consume the final live figure assets,
  not preview PNGs, deprecated legacy panels, diagnostic exports or stale
  intermediary files that happen to share similar names.
- Deprecated or exploratory figure-builder scripts must never write into the
  live manuscript figure slots referenced by `Figure_1.pdf` through
  `Figure_N.pdf` or the `Fig*.pdf` source assets used to build them.
- After rebuilding `Manuscript_with_Figures.docx`, verify the embedded figure
  set from the DOCX itself by visual inspection or by inspecting the packed
  media files. Do not assume that correct standalone PDFs guarantee correct
  embedded figures.
- After copying a manuscript package to a submission directory, reopen or
  inspect the copied DOCX and copied figure files there. Do not treat the
  source workspace files as proof that the packaged copy is synchronized.
- Figure legends must be checked against the actual rendered figures, not just
  against intended panel plans or file names. Panel letters, panel order and
  panel descriptions must match the delivered figure exactly.
- If figure composition changes panel order during assembly, update the figure
  legend and any panel-level mentions in the manuscript at the same time.
- A submission-facing manuscript should include a concise declaration block
  when the target journal expects it. At minimum, check whether Author
  contributions, Funding, Conflict of interest or Competing interests, Data
  availability statement, Ethics statement and Acknowledgments are required.
- Declaration language should be plain and concise. If a section is truly not
  available and the target journal permits this, use a brief statement such as
  `Not available.` rather than leaving the section implicit.

## 12. Final Checks

- Title <= 14 words.
- Abstract <= 280 words.
- Keywords <= 5.
- No caret-style scientific notation such as `10^-25`.
- Gene symbols in body text and figure legends are italicized.
- Figure captions use `Figure N.` format.
- No figure title is embedded in the manuscript body outside captions.
- No repository placeholders remain.
- No phrases: `framework`, `Layer`, `agentic`, `test bed`,
  `reviewer-auditable`, `fully released`, `bridge the gap`, `frontier`.
- No internal-analysis labels such as `top-500`, `top-200`, `W1/W2/W5`,
  `bundle`, `submission-capable`, or project-directory names remain in the
  submission-facing manuscript.
- Discussion contains a clear limitation paragraph before the closing
  conclusion.
- If a figure-embedded reading copy is delivered, the embedded figure set is
  complete, appears in ascending citation order, and uses final rather than
  deprecated or preview figure assets.
- The packaged submission copy has been checked directly rather than inferred
  from the source manuscript.
- Figure legends have been checked against the rendered delivery figures and
  not just against manuscript intention.
- Required declaration sections have been checked explicitly rather than
  assumed to live in front matter only.
- If a figure-embedded reading copy is delivered, the embedded figure set is
  complete, appears in ascending citation order, and uses final rather than
  deprecated or preview figure assets.
- The packaged submission copy has been checked directly rather than inferred
  from the source manuscript.
