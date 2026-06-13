#!/usr/bin/env python3
from __future__ import annotations

import hashlib
import json
import re
import shutil
import uuid
import zipfile
from pathlib import Path
from xml.sax.saxutils import escape as xml_escape

from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn


PROJECT = Path("/Volumes/Lenovo K122/SCLC")
PRE_ZOTERO = PROJECT / "output" / "manuscript" / "SCLC_post_GWAS_inherited_risk_architecture.pre_zotero.docx"
DOCX_PATH = PROJECT / "output" / "manuscript" / "SCLC_post_GWAS_inherited_risk_architecture.docx"

BODY_FONT = "Times New Roman"
BODY_SIZE_PT = 12
BIB_SIZE_PT = 12

NUM_TO_KEY = {
    1: "amos2008",
    2: "hung2008",
    3: "thorgeirsson2008",
    4: "mckay2017",
    5: "george2015",
    6: "rudin2019",
    7: "gay2021",
    8: "baine2020",
    9: "chan2021",
    10: "willer2010",
    11: "chang2015",
    12: "meng2025",
    13: "wei2026",
    14: "deleeuw2015",
    15: "gtex2020",
    16: "tgp2015",
    17: "wang2020",
    18: "zhao2024",
    19: "avsec2026",
    20: "theodoris2023",
    21: "ahlmann2025",
    22: "christensen2014",
    23: "long2022",
    24: "benjamini1995",
    25: "costanzo2025",
    26: "law2024",
    27: "schnitzler2024",
    28: "dorans2025",
    29: "zhou2025",
    30: "fu2026",
    31: "strober2025",
    32: "byun2022",
}


REFS_CSL = {
    "amos2008": {
        "id": "amos2008",
        "type": "article-journal",
        "title": "Genome-wide association scan of tag SNPs identifies a susceptibility locus for lung cancer at 15q25.1",
        "author": [
            {"family": "Amos", "given": "Christopher I."},
            {"family": "Wu", "given": "Xifeng"},
            {"family": "Broderick", "given": "Peter"},
            {"literal": "et al."},
        ],
        "container-title": "Nature Genetics",
        "container-title-short": "Nat Genet",
        "issued": {"date-parts": [[2008]]},
        "volume": "40",
        "issue": "5",
        "page": "616-622",
        "DOI": "10.1038/ng.109",
    },
    "hung2008": {
        "id": "hung2008",
        "type": "article-journal",
        "title": "A susceptibility locus for lung cancer maps to nicotinic acetylcholine receptor subunit genes on 15q25",
        "author": [
            {"family": "Hung", "given": "Rayjean J."},
            {"family": "McKay", "given": "James D."},
            {"family": "Gaborieau", "given": "Valerie"},
            {"literal": "et al."},
        ],
        "container-title": "Nature",
        "container-title-short": "Nature",
        "issued": {"date-parts": [[2008]]},
        "volume": "452",
        "issue": "7187",
        "page": "633-637",
        "DOI": "10.1038/nature06885",
    },
    "thorgeirsson2008": {
        "id": "thorgeirsson2008",
        "type": "article-journal",
        "title": "A variant associated with nicotine dependence, lung cancer and peripheral arterial disease",
        "author": [
            {"family": "Thorgeirsson", "given": "Thorgeir E."},
            {"family": "Geller", "given": "Frank"},
            {"family": "Sulem", "given": "Patrick"},
            {"literal": "et al."},
        ],
        "container-title": "Nature",
        "container-title-short": "Nature",
        "issued": {"date-parts": [[2008]]},
        "volume": "452",
        "issue": "7187",
        "page": "638-642",
        "DOI": "10.1038/nature06846",
    },
    "mckay2017": {
        "id": "mckay2017",
        "type": "article-journal",
        "title": "Large-scale association analysis identifies new lung cancer susceptibility loci and heterogeneity in genetic susceptibility across histological subtypes",
        "author": [
            {"literal": "SpiroMeta Consortium"},
            {"family": "McKay", "given": "James D."},
            {"family": "Hung", "given": "Rayjean J."},
            {"literal": "et al."},
        ],
        "container-title": "Nature Genetics",
        "container-title-short": "Nat Genet",
        "issued": {"date-parts": [[2017]]},
        "volume": "49",
        "issue": "7",
        "page": "1126-1132",
        "DOI": "10.1038/ng.3892",
    },
    "george2015": {
        "id": "george2015",
        "type": "article-journal",
        "title": "Comprehensive genomic profiles of small cell lung cancer",
        "author": [
            {"family": "George", "given": "Julie"},
            {"family": "Lim", "given": "Jing Shan"},
            {"family": "Jang", "given": "Se Jin"},
            {"literal": "et al."},
        ],
        "container-title": "Nature",
        "container-title-short": "Nature",
        "issued": {"date-parts": [[2015]]},
        "volume": "524",
        "issue": "7563",
        "page": "47-53",
        "DOI": "10.1038/nature14664",
    },
    "rudin2019": {
        "id": "rudin2019",
        "type": "article-journal",
        "title": "Molecular subtypes of small cell lung cancer: a synthesis of human and mouse model data",
        "author": [
            {"family": "Rudin", "given": "Charles M."},
            {"family": "Poirier", "given": "John T."},
            {"family": "Byers", "given": "Lauren Averett"},
            {"literal": "et al."},
        ],
        "container-title": "Nature Reviews Cancer",
        "container-title-short": "Nat Rev Cancer",
        "issued": {"date-parts": [[2019]]},
        "volume": "19",
        "issue": "5",
        "page": "289-297",
        "DOI": "10.1038/s41568-019-0133-9",
    },
    "gay2021": {
        "id": "gay2021",
        "type": "article-journal",
        "title": "Patterns of transcription factor programs and immune pathway activation define four major subtypes of SCLC with distinct therapeutic vulnerabilities",
        "author": [
            {"family": "Gay", "given": "Carl M."},
            {"family": "Stewart", "given": "C. Allison"},
            {"family": "Park", "given": "Elizabeth M."},
            {"literal": "et al."},
        ],
        "container-title": "Cancer Cell",
        "container-title-short": "Cancer Cell",
        "issued": {"date-parts": [[2021]]},
        "volume": "39",
        "issue": "3",
        "page": "346-360.e7",
        "DOI": "10.1016/j.ccell.2020.12.014",
    },
    "baine2020": {
        "id": "baine2020",
        "type": "article-journal",
        "title": "SCLC Subtypes Defined by ASCL1, NEUROD1, POU2F3, and YAP1: A Comprehensive Immunohistochemical and Histopathologic Characterization",
        "author": [
            {"family": "Baine", "given": "Marina K."},
            {"family": "Hsieh", "given": "Min-Shu"},
            {"family": "Lai", "given": "W. Victoria"},
            {"literal": "et al."},
        ],
        "container-title": "Journal of Thoracic Oncology",
        "container-title-short": "J Thorac Oncol",
        "issued": {"date-parts": [[2020]]},
        "volume": "15",
        "issue": "12",
        "page": "1823-1835",
        "DOI": "10.1016/j.jtho.2020.09.009",
    },
    "chan2021": {
        "id": "chan2021",
        "type": "article-journal",
        "title": "Signatures of plasticity, metastasis, and immunosuppression in an atlas of human small cell lung cancer",
        "author": [
            {"family": "Chan", "given": "Joseph M."},
            {"family": "Quintanal-Villalonga", "given": "Álvaro"},
            {"family": "Gao", "given": "Vianne Ran"},
            {"literal": "et al."},
        ],
        "container-title": "Cancer Cell",
        "container-title-short": "Cancer Cell",
        "issued": {"date-parts": [[2021]]},
        "volume": "39",
        "issue": "11",
        "page": "1479-1496.e18",
        "DOI": "10.1016/j.ccell.2021.09.008",
    },
    "willer2010": {
        "id": "willer2010",
        "type": "article-journal",
        "title": "METAL: fast and efficient meta-analysis of genomewide association scans",
        "author": [
            {"family": "Willer", "given": "Cristen J."},
            {"family": "Li", "given": "Yun"},
            {"family": "Abecasis", "given": "Gonçalo R."},
        ],
        "container-title": "Bioinformatics",
        "container-title-short": "Bioinformatics",
        "issued": {"date-parts": [[2010]]},
        "volume": "26",
        "issue": "17",
        "page": "2190-2191",
        "DOI": "10.1093/bioinformatics/btq340",
    },
    "chang2015": {
        "id": "chang2015",
        "type": "article-journal",
        "title": "Second-generation PLINK: rising to the challenge of larger and richer datasets",
        "author": [
            {"family": "Chang", "given": "Christopher C."},
            {"family": "Chow", "given": "Carson C."},
            {"family": "Tellier", "given": "Laurent C. A. M."},
            {"literal": "et al."},
        ],
        "container-title": "GigaScience",
        "container-title-short": "Gigascience",
        "issued": {"date-parts": [[2015]]},
        "volume": "4",
        "issue": "1",
        "page": "7",
        "DOI": "10.1186/s13742-015-0047-8",
    },
    "meng2025": {
        "id": "meng2025",
        "type": "article-journal",
        "title": "Transformer-based deep learning enhances discovery in migraine GWAS",
        "author": [
            {"family": "Meng", "given": "Ziang"},
            {"family": "Song", "given": "Yingchao"},
            {"family": "Jiang", "given": "Yue"},
            {"literal": "et al."},
        ],
        "container-title": "Nature Communications",
        "container-title-short": "Nat Commun",
        "issued": {"date-parts": [[2025]]},
        "volume": "16",
        "page": "11023",
        "DOI": "10.1038/s41467-025-65991-7",
    },
    "wei2026": {
        "id": "wei2026",
        "type": "article-journal",
        "title": "Transformer-based InsightGWAS improves GERD genetic discovery via pretraining on GWAS for major depressive disorder",
        "author": [
            {"family": "Wei", "given": "Yunhai"},
            {"family": "Meng", "given": "Ziang"},
            {"family": "Wang", "given": "Xianjin"},
            {"literal": "et al."},
        ],
        "container-title": "Communications Biology",
        "container-title-short": "Commun Biol",
        "issued": {"date-parts": [[2026]]},
        "volume": "9",
        "page": "2",
        "DOI": "10.1038/s42003-025-09177-3",
    },
    "deleeuw2015": {
        "id": "deleeuw2015",
        "type": "article-journal",
        "title": "MAGMA: Generalized Gene-Set Analysis of GWAS Data",
        "author": [
            {"family": "de Leeuw", "given": "Christiaan A."},
            {"family": "Mooij", "given": "Joris M."},
            {"family": "Heskes", "given": "Tom"},
            {"family": "Posthuma", "given": "Danielle"},
        ],
        "container-title": "PLOS Computational Biology",
        "container-title-short": "PLoS Comput Biol",
        "issued": {"date-parts": [[2015]]},
        "volume": "11",
        "issue": "4",
        "page": "e1004219",
        "DOI": "10.1371/journal.pcbi.1004219",
    },
    "gtex2020": {
        "id": "gtex2020",
        "type": "article-journal",
        "title": "The GTEx Consortium atlas of genetic regulatory effects across human tissues",
        "author": [{"literal": "GTEx Consortium"}],
        "container-title": "Science",
        "container-title-short": "Science",
        "issued": {"date-parts": [[2020]]},
        "volume": "369",
        "issue": "6509",
        "page": "1318-1330",
        "DOI": "10.1126/science.aaz1776",
    },
    "tgp2015": {
        "id": "tgp2015",
        "type": "article-journal",
        "title": "A global reference for human genetic variation",
        "author": [{"literal": "1000 Genomes Project Consortium"}],
        "container-title": "Nature",
        "container-title-short": "Nature",
        "issued": {"date-parts": [[2015]]},
        "volume": "526",
        "issue": "7571",
        "page": "68-74",
        "DOI": "10.1038/nature15393",
    },
    "wang2020": {
        "id": "wang2020",
        "type": "article-journal",
        "title": "A Simple New Approach to Variable Selection in Regression, with Application to Genetic Fine Mapping",
        "author": [
            {"family": "Wang", "given": "Gao"},
            {"family": "Sarkar", "given": "Abhishek"},
            {"family": "Carbonetto", "given": "Peter"},
            {"family": "Stephens", "given": "Matthew"},
        ],
        "container-title": "Journal of the Royal Statistical Society Series B: Statistical Methodology",
        "container-title-short": "J R Stat Soc Series B",
        "issued": {"date-parts": [[2020]]},
        "volume": "82",
        "issue": "5",
        "page": "1273-1300",
        "DOI": "10.1111/rssb.12388",
    },
    "zhao2024": {
        "id": "zhao2024",
        "type": "article-journal",
        "title": "Adjusting for genetic confounders in transcriptome-wide association studies improves discovery of risk genes of complex traits",
        "author": [
            {"family": "Zhao", "given": "Siming"},
            {"family": "Crouse", "given": "Wesley"},
            {"family": "Qian", "given": "Sheng"},
            {"literal": "et al."},
        ],
        "container-title": "Nature Genetics",
        "container-title-short": "Nat Genet",
        "issued": {"date-parts": [[2024]]},
        "volume": "56",
        "issue": "2",
        "page": "336-347",
        "DOI": "10.1038/s41588-023-01648-9",
    },
    "avsec2026": {
        "id": "avsec2026",
        "type": "article-journal",
        "title": "Advancing regulatory variant effect prediction with AlphaGenome",
        "author": [
            {"family": "Avsec", "given": "Žiga"},
            {"family": "Latysheva", "given": "Natasha"},
            {"family": "Cheng", "given": "Jun"},
            {"literal": "et al."},
        ],
        "container-title": "Nature",
        "container-title-short": "Nature",
        "issued": {"date-parts": [[2026]]},
        "volume": "649",
        "issue": "8099",
        "page": "1206-1218",
        "DOI": "10.1038/s41586-025-10014-0",
    },
    "theodoris2023": {
        "id": "theodoris2023",
        "type": "article-journal",
        "title": "Transfer learning enables predictions in network biology",
        "author": [
            {"family": "Theodoris", "given": "Christina V."},
            {"family": "Xiao", "given": "Ling"},
            {"family": "Chopra", "given": "Anant"},
            {"literal": "et al."},
        ],
        "container-title": "Nature",
        "container-title-short": "Nature",
        "issued": {"date-parts": [[2023]]},
        "volume": "618",
        "issue": "7965",
        "page": "616-624",
        "DOI": "10.1038/s41586-023-06139-9",
    },
    "ahlmann2025": {
        "id": "ahlmann2025",
        "type": "article-journal",
        "title": "Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines",
        "author": [
            {"family": "Ahlmann-Eltze", "given": "Constantin"},
            {"family": "Huber", "given": "Wolfgang"},
            {"family": "Anders", "given": "Simon"},
        ],
        "container-title": "Nature Methods",
        "container-title-short": "Nat Methods",
        "issued": {"date-parts": [[2025]]},
        "volume": "22",
        "issue": "8",
        "page": "1657-1661",
        "DOI": "10.1038/s41592-025-02772-6",
    },
    "christensen2014": {
        "id": "christensen2014",
        "type": "article-journal",
        "title": "Targeting Transcriptional Addictions in Small Cell Lung Cancer with a Covalent CDK7 Inhibitor",
        "author": [
            {"family": "Christensen", "given": "Camilla L."},
            {"family": "Kwiatkowski", "given": "Nicholas"},
            {"family": "Abraham", "given": "Brian J."},
            {"literal": "et al."},
        ],
        "container-title": "Cancer Cell",
        "container-title-short": "Cancer Cell",
        "issued": {"date-parts": [[2014]]},
        "volume": "26",
        "issue": "6",
        "page": "909-922",
        "DOI": "10.1016/j.ccell.2014.10.019",
    },
    "long2022": {
        "id": "long2022",
        "type": "article-journal",
        "title": "Functional studies of lung cancer GWAS beyond association",
        "author": [
            {"family": "Long", "given": "Erping"},
            {"family": "Patel", "given": "Harsh"},
            {"family": "Byun", "given": "Jinyoung"},
            {"family": "Amos", "given": "Christopher I."},
            {"family": "Choi", "given": "Jiyeon"},
        ],
        "container-title": "Human Molecular Genetics",
        "container-title-short": "Hum Mol Genet",
        "issued": {"date-parts": [[2022]]},
        "volume": "31",
        "issue": "R1",
        "page": "R22-R36",
        "DOI": "10.1093/hmg/ddac140",
    },
    "costanzo2025": {
        "id": "costanzo2025",
        "type": "article-journal",
        "title": "Realizing the promise of genome-wide association studies for effector gene prediction",
        "author": [
            {"family": "Costanzo", "given": "Maria C."},
            {"family": "Harris", "given": "Laura W."},
            {"family": "Ji", "given": "Yue"},
            {"literal": "et al."},
        ],
        "container-title": "Nature Genetics",
        "container-title-short": "Nat Genet",
        "issued": {"date-parts": [[2025]]},
        "volume": "57",
        "issue": "7",
        "page": "1578-1587",
        "DOI": "10.1038/s41588-025-02210-5",
    },
    "law2024": {
        "id": "law2024",
        "type": "article-journal",
        "title": "Systematic prioritization of functional variants and effector genes underlying colorectal cancer risk",
        "author": [
            {"family": "Law", "given": "Philip J."},
            {"family": "Studd", "given": "James"},
            {"family": "Smith", "given": "James"},
            {"literal": "et al."},
        ],
        "container-title": "Nature Genetics",
        "container-title-short": "Nat Genet",
        "issued": {"date-parts": [[2024]]},
        "volume": "56",
        "issue": "10",
        "page": "2104-2111",
        "DOI": "10.1038/s41588-024-01900-w",
    },
    "schnitzler2024": {
        "id": "schnitzler2024",
        "type": "article-journal",
        "title": "Convergence of coronary artery disease genes onto endothelial cell programs",
        "author": [
            {"family": "Schnitzler", "given": "Gavin R."},
            {"family": "Kang", "given": "Helen"},
            {"family": "Fang", "given": "Shi"},
            {"literal": "et al."},
        ],
        "container-title": "Nature",
        "container-title-short": "Nature",
        "issued": {"date-parts": [[2024]]},
        "volume": "626",
        "issue": "8000",
        "page": "799-807",
        "DOI": "10.1038/s41586-024-07022-x",
    },
    "dorans2025": {
        "id": "dorans2025",
        "type": "article-journal",
        "title": "Linking regulatory variants to target genes by integrating single-cell multiome methods and genomic distance",
        "author": [
            {"family": "Dorans", "given": "Elizabeth"},
            {"family": "Jagadeesh", "given": "Karthik"},
            {"family": "Dey", "given": "Kushal"},
            {"family": "Price", "given": "Alkes L."},
        ],
        "container-title": "Nature Genetics",
        "container-title-short": "Nat Genet",
        "issued": {"date-parts": [[2025]]},
        "volume": "57",
        "issue": "7",
        "page": "1649-1658",
        "DOI": "10.1038/s41588-025-02220-3",
    },
    "zhou2025": {
        "id": "zhou2025",
        "type": "article-journal",
        "title": "scPrediXcan integrates deep learning methods and single-cell data into a cell-type-specific transcriptome-wide association study framework",
        "author": [
            {"family": "Zhou", "given": "Yichao"},
            {"family": "Adeluwa", "given": "Temidayo"},
            {"family": "Zhu", "given": "Lisha"},
            {"literal": "et al."},
        ],
        "container-title": "Cell Genomics",
        "container-title-short": "Cell Genom",
        "issued": {"date-parts": [[2025]]},
        "volume": "5",
        "issue": "5",
        "page": "100875",
        "DOI": "10.1016/j.xgen.2025.100875",
    },
    "fu2026": {
        "id": "fu2026",
        "type": "article-journal",
        "title": "Single-cell eQTL mapping reveals cell-type-specific genetic regulation in lung cancer",
        "author": [
            {"family": "Fu", "given": "Yating"},
            {"family": "Wang", "given": "Yi"},
            {"family": "Jin", "given": "Chen"},
            {"literal": "et al."},
        ],
        "container-title": "Cell Genomics",
        "container-title-short": "Cell Genom",
        "issued": {"date-parts": [[2026]]},
        "volume": "6",
        "issue": "3",
        "page": "101100",
        "DOI": "10.1016/j.xgen.2025.101100",
    },
    "strober2025": {
        "id": "strober2025",
        "type": "article-journal",
        "title": "Fine-mapping causal tissues and genes at disease-associated loci",
        "author": [
            {"family": "Strober", "given": "Benjamin J."},
            {"family": "Zhang", "given": "Martin Jinye"},
            {"family": "Amariuta", "given": "Tiffany"},
            {"literal": "et al."},
        ],
        "container-title": "Nature Genetics",
        "container-title-short": "Nat Genet",
        "issued": {"date-parts": [[2025]]},
        "volume": "57",
        "issue": "1",
        "page": "42-52",
        "DOI": "10.1038/s41588-024-01994-2",
    },
    "byun2022": {
        "id": "byun2022",
        "type": "article-journal",
        "title": "Cross-ancestry genome-wide meta-analysis of 61,047 cases and 947,237 controls identifies new susceptibility loci contributing to lung cancer",
        "author": [
            {"family": "Byun", "given": "Jinyoung"},
            {"family": "Han", "given": "Younghun"},
            {"family": "Li", "given": "Yafang"},
            {"literal": "et al."},
        ],
        "container-title": "Nature Genetics",
        "container-title-short": "Nat Genet",
        "issued": {"date-parts": [[2022]]},
        "volume": "54",
        "issue": "8",
        "page": "1167-1177",
        "DOI": "10.1038/s41588-022-01115-x",
    },
    "benjamini1995": {
        "id": "benjamini1995",
        "type": "article-journal",
        "title": "Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing",
        "author": [
            {"family": "Benjamini", "given": "Yoav"},
            {"family": "Hochberg", "given": "Yosef"},
        ],
        "container-title": "Journal of the Royal Statistical Society Series B: Statistical Methodology",
        "container-title-short": "J R Stat Soc Series B",
        "issued": {"date-parts": [[1995]]},
        "volume": "57",
        "issue": "1",
        "page": "289-300",
        "DOI": "10.1111/j.2517-6161.1995.tb02031.x",
    },
}


REFS_TEXT = {
    "amos2008": "Amos CI, Wu X, Broderick P, et al. Genome-wide association scan of tag SNPs identifies a susceptibility locus for lung cancer at 15q25.1. Nat Genet. 2008;40(5):616-622. doi:10.1038/ng.109.",
    "hung2008": "Hung RJ, McKay JD, Gaborieau V, et al. A susceptibility locus for lung cancer maps to nicotinic acetylcholine receptor subunit genes on 15q25. Nature. 2008;452(7187):633-637. doi:10.1038/nature06885.",
    "thorgeirsson2008": "Thorgeirsson TE, Geller F, Sulem P, et al. A variant associated with nicotine dependence, lung cancer and peripheral arterial disease. Nature. 2008;452(7187):638-642. doi:10.1038/nature06846.",
    "mckay2017": "McKay JD, Hung RJ, Han Y, et al. Large-scale association analysis identifies new lung cancer susceptibility loci and heterogeneity in genetic susceptibility across histological subtypes. Nat Genet. 2017;49(7):1126-1132. doi:10.1038/ng.3892.",
    "george2015": "George J, Lim JS, Jang SJ, et al. Comprehensive genomic profiles of small cell lung cancer. Nature. 2015;524(7563):47-53. doi:10.1038/nature14664.",
    "rudin2019": "Rudin CM, Poirier JT, Byers LA, et al. Molecular subtypes of small cell lung cancer: a synthesis of human and mouse model data. Nat Rev Cancer. 2019;19(5):289-297. doi:10.1038/s41568-019-0133-9.",
    "gay2021": "Gay CM, Stewart CA, Park EM, et al. Patterns of transcription factor programs and immune pathway activation define four major subtypes of SCLC with distinct therapeutic vulnerabilities. Cancer Cell. 2021;39(3):346-360.e7. doi:10.1016/j.ccell.2020.12.014.",
    "baine2020": "Baine MK, Hsieh MS, Lai WV, et al. SCLC subtypes defined by ASCL1, NEUROD1, POU2F3, and YAP1: a comprehensive immunohistochemical and histopathologic characterization. J Thorac Oncol. 2020;15(12):1823-1835. doi:10.1016/j.jtho.2020.09.009.",
    "chan2021": "Chan JM, Quintanal-Villalonga A, Gao VR, et al. Signatures of plasticity, metastasis, and immunosuppression in an atlas of human small cell lung cancer. Cancer Cell. 2021;39(11):1479-1496.e18. doi:10.1016/j.ccell.2021.09.008.",
    "willer2010": "Willer CJ, Li Y, Abecasis GR. METAL: fast and efficient meta-analysis of genomewide association scans. Bioinformatics. 2010;26(17):2190-2191. doi:10.1093/bioinformatics/btq340.",
    "chang2015": "Chang CC, Chow CC, Tellier LCAM, et al. Second-generation PLINK: rising to the challenge of larger and richer datasets. Gigascience. 2015;4:7. doi:10.1186/s13742-015-0047-8.",
    "meng2025": "Meng Z, Song Y, Jiang Y, et al. Transformer-based deep learning enhances discovery in migraine GWAS. Nat Commun. 2025;16:11023. doi:10.1038/s41467-025-65991-7.",
    "wei2026": "Wei Y, Meng Z, Wang X, et al. Transformer-based InsightGWAS improves GERD genetic discovery via pretraining on GWAS for major depressive disorder. Commun Biol. 2026;9:2. doi:10.1038/s42003-025-09177-3.",
    "deleeuw2015": "de Leeuw CA, Mooij JM, Heskes T, Posthuma D. MAGMA: generalized gene-set analysis of GWAS data. PLoS Comput Biol. 2015;11(4):e1004219. doi:10.1371/journal.pcbi.1004219.",
    "gtex2020": "GTEx Consortium. The GTEx Consortium atlas of genetic regulatory effects across human tissues. Science. 2020;369(6509):1318-1330. doi:10.1126/science.aaz1776.",
    "tgp2015": "1000 Genomes Project Consortium. A global reference for human genetic variation. Nature. 2015;526(7571):68-74. doi:10.1038/nature15393.",
    "wang2020": "Wang G, Sarkar A, Carbonetto P, Stephens M. A simple new approach to variable selection in regression, with application to genetic fine mapping. J R Stat Soc Series B Stat Methodol. 2020;82(5):1273-1300. doi:10.1111/rssb.12388.",
    "zhao2024": "Zhao S, Crouse W, Qian S, et al. Adjusting for genetic confounders in transcriptome-wide association studies improves discovery of risk genes of complex traits. Nat Genet. 2024;56(2):336-347. doi:10.1038/s41588-023-01648-9.",
    "avsec2026": "Avsec Z, Latysheva N, Cheng J, et al. Advancing regulatory variant effect prediction with AlphaGenome. Nature. 2026;649(8099):1206-1218. doi:10.1038/s41586-025-10014-0.",
    "theodoris2023": "Theodoris CV, Xiao L, Chopra A, et al. Transfer learning enables predictions in network biology. Nature. 2023;618(7965):616-624. doi:10.1038/s41586-023-06139-9.",
    "ahlmann2025": "Ahlmann-Eltze C, Huber W, Anders S. Deep-learning-based gene perturbation effect prediction does not yet outperform simple linear baselines. Nat Methods. 2025;22(8):1657-1661. doi:10.1038/s41592-025-02772-6.",
    "christensen2014": "Christensen CL, Kwiatkowski N, Abraham BJ, et al. Targeting transcriptional addictions in small cell lung cancer with a covalent CDK7 inhibitor. Cancer Cell. 2014;26(6):909-922. doi:10.1016/j.ccell.2014.10.019.",
    "long2022": "Long E, Patel H, Byun J, Amos CI, Choi J. Functional studies of lung cancer GWAS beyond association. Hum Mol Genet. 2022;31(R1):R22-R36. doi:10.1093/hmg/ddac140.",
    "costanzo2025": "Costanzo MC, Harris LW, Ji Y, et al. Realizing the promise of genome-wide association studies for effector gene prediction. Nat Genet. 2025;57(7):1578-1587. doi:10.1038/s41588-025-02210-5.",
    "law2024": "Law PJ, Studd J, Smith J, et al. Systematic prioritization of functional variants and effector genes underlying colorectal cancer risk. Nat Genet. 2024;56(10):2104-2111. doi:10.1038/s41588-024-01900-w.",
    "schnitzler2024": "Schnitzler GR, Kang H, Fang S, et al. Convergence of coronary artery disease genes onto endothelial cell programs. Nature. 2024;626(8000):799-807. doi:10.1038/s41586-024-07022-x.",
    "dorans2025": "Dorans E, Jagadeesh K, Dey K, Price AL. Linking regulatory variants to target genes by integrating single-cell multiome methods and genomic distance. Nat Genet. 2025;57(7):1649-1658. doi:10.1038/s41588-025-02220-3.",
    "zhou2025": "Zhou Y, Adeluwa T, Zhu L, et al. scPrediXcan integrates deep learning methods and single-cell data into a cell-type-specific transcriptome-wide association study framework. Cell Genom. 2025;5(5):100875. doi:10.1016/j.xgen.2025.100875.",
    "fu2026": "Fu Y, Wang Y, Jin C, et al. Single-cell eQTL mapping reveals cell-type-specific genetic regulation in lung cancer. Cell Genom. 2026;6(3):101100. doi:10.1016/j.xgen.2025.101100.",
    "strober2025": "Strober BJ, Zhang MJ, Amariuta T, et al. Fine-mapping causal tissues and genes at disease-associated loci. Nat Genet. 2025;57(1):42-52. doi:10.1038/s41588-024-01994-2.",
    "byun2022": "Byun J, Han Y, Li Y, et al. Cross-ancestry genome-wide meta-analysis of 61,047 cases and 947,237 controls identifies new susceptibility loci contributing to lung cancer. Nat Genet. 2022;54(8):1167-1177. doi:10.1038/s41588-022-01115-x.",
    "benjamini1995": "Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B Stat Methodol. 1995;57(1):289-300. doi:10.1111/j.2517-6161.1995.tb02031.x.",
}


CITE_PAT = re.compile(r"\[(\d+(?:\s*[-,]\s*\d+)*)\]")
ZOTERO_KEY_ALPHABET = "23456789ABCDEFGHIJKLMNPQRSTUVWXYZ"
LIBRARY_ID = None
GENE_SYMBOLS = sorted(
    {
        "ALDH1A2",
        "ASCL1",
        "CALU",
        "CD151",
        "CDK7",
        "CHRNA3",
        "CHRNA5",
        "CHRNB4",
        "CMBL",
        "FBP2",
        "FRMD4B",
        "GPX1",
        "HYKK",
        "IREB2",
        "KCTD15",
        "MTHFD2",
        "MTMR2",
        "NAPRT",
        "NEUROD1",
        "NMI",
        "OGDH",
        "PNPO",
        "POGLUT1",
        "POU2F3",
        "PPP1CB",
        "PTGR2",
        "RACGAP1",
        "S100A1",
        "SF3B3",
        "SUFU",
        "SVIP",
        "SYCE1L",
        "TICRR",
        "TOP3A",
        "TRIM31",
        "YAP1",
    },
    key=len,
    reverse=True,
)
GENE_RE = "|".join(re.escape(g) for g in GENE_SYMBOLS)
INLINE_PAT = re.compile(rf"10\^(-?\d+)|(?<![A-Za-z0-9])({GENE_RE})(?![A-Za-z0-9])")


def make_rpr(font=BODY_FONT, size_pt=BODY_SIZE_PT, italic=False, superscript=False):
    rpr = OxmlElement("w:rPr")
    rfonts = OxmlElement("w:rFonts")
    rfonts.set(qn("w:ascii"), font)
    rfonts.set(qn("w:hAnsi"), font)
    rfonts.set(qn("w:eastAsia"), font)
    rpr.append(rfonts)
    sz = OxmlElement("w:sz")
    sz.set(qn("w:val"), str(int(size_pt * 2)))
    rpr.append(sz)
    if italic:
        rpr.append(OxmlElement("w:i"))
    if superscript:
        va = OxmlElement("w:vertAlign")
        va.set(qn("w:val"), "superscript")
        rpr.append(va)
    return rpr


def make_run(text, size_pt=BODY_SIZE_PT, italic=False, superscript=False):
    r = OxmlElement("w:r")
    r.append(make_rpr(size_pt=size_pt, italic=italic, superscript=superscript))
    t = OxmlElement("w:t")
    t.set(qn("xml:space"), "preserve")
    t.text = text
    r.append(t)
    return r


def formatted_text_runs(text: str, size_pt=BODY_SIZE_PT) -> list:
    runs = []
    pos = 0
    for m in INLINE_PAT.finditer(text):
        if m.start() > pos:
            runs.append(make_run(text[pos : m.start()], size_pt=size_pt))
        if m.group(1) is not None:
            runs.append(make_run("10", size_pt=size_pt))
            runs.append(make_run(m.group(1), size_pt=size_pt, superscript=True))
        else:
            runs.append(make_run(m.group(2), size_pt=size_pt, italic=True))
        pos = m.end()
    if pos < len(text):
        runs.append(make_run(text[pos:], size_pt=size_pt))
    return runs


def make_field_char(kind):
    r = OxmlElement("w:r")
    fc = OxmlElement("w:fldChar")
    fc.set(qn("w:fldCharType"), kind)
    r.append(fc)
    return r


def make_instr(text):
    r = OxmlElement("w:r")
    instr = OxmlElement("w:instrText")
    instr.set(qn("xml:space"), "preserve")
    instr.text = text
    r.append(instr)
    return r


def zotero_key(seed: str) -> str:
    h = hashlib.sha1(seed.encode("utf-8")).digest()
    n = int.from_bytes(h[:8], "big")
    out = []
    for _ in range(8):
        out.append(ZOTERO_KEY_ALPHABET[n % 32])
        n //= 32
    return "".join(out)


LIBRARY_ID = zotero_key("sclc-post-gwas-library")


def expand_numbers(content: str) -> list[int]:
    nums = []
    for part in content.split(","):
        part = part.strip()
        if "-" in part:
            a, b = part.split("-", 1)
            nums.extend(range(int(a.strip()), int(b.strip()) + 1))
        else:
            nums.append(int(part))
    return nums


def collapse(nums: list[int]) -> str:
    nums = sorted(set(nums))
    out = []
    i = 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
            j += 1
        if j >= i + 2:
            out.append(f"{nums[i]}-{nums[j]}")
        elif j == i + 1:
            out.append(f"{nums[i]},{nums[j]}")
        else:
            out.append(str(nums[i]))
        i = j + 1
    return ",".join(out)


def citation_items(keys: list[str]) -> list[dict]:
    items = []
    for key in keys:
        item_key = zotero_key(key)
        uri = f"http://zotero.org/users/local/{LIBRARY_ID}/items/{item_key}"
        items.append({"id": key, "uris": [uri], "uri": [uri], "itemData": REFS_CSL[key]})
    return items


def citation_runs(keys: list[str], label: str) -> list:
    csl = {
        "citationID": uuid.uuid4().hex,
        "properties": {"formattedCitation": label, "plainCitation": label, "noteIndex": 0},
        "citationItems": citation_items(keys),
        "schema": "https://github.com/citation-style-language/schema/raw/master/csl-citation.json",
    }
    instr = " ADDIN ZOTERO_ITEM CSL_CITATION " + json.dumps(csl, ensure_ascii=False) + " "
    return [
        make_field_char("begin"),
        make_instr(instr),
        make_field_char("separate"),
        make_run(label),
        make_field_char("end"),
    ]


def clear_paragraph_content(p) -> None:
    el = p._element
    removable = {qn("w:r"), qn("w:hyperlink"), qn("w:bookmarkStart"), qn("w:bookmarkEnd")}
    for child in list(el):
        if child.tag in removable:
            el.remove(child)


def find_heading_index(doc: Document, heading: str) -> int | None:
    for i, p in enumerate(doc.paragraphs):
        if p.text.strip().lower() == heading.lower():
            return i
    return None


def first_appearance_order(paragraphs) -> list[str]:
    seen = set()
    order = []
    for p in paragraphs:
        for m in CITE_PAT.finditer(p.text):
            for n in expand_numbers(m.group(1)):
                key = NUM_TO_KEY.get(n)
                if key and key not in seen:
                    seen.add(key)
                    order.append(key)
    return order


def replace_citations(paragraphs, key_to_new: dict[str, int]) -> None:
    for p in paragraphs:
        text = p.text
        if not text or (not CITE_PAT.search(text) and not INLINE_PAT.search(text)):
            continue
        clear_paragraph_content(p)
        pos = 0
        for m in CITE_PAT.finditer(text):
            start, end = m.span()
            if start > pos:
                for run in formatted_text_runs(text[pos:start]):
                    p._element.append(run)
            old_nums = expand_numbers(m.group(1))
            keys = []
            for n in old_nums:
                key = NUM_TO_KEY.get(n)
                if key and key not in keys:
                    keys.append(key)
            sorted_keys = sorted(keys, key=lambda k: key_to_new[k])
            label = "[" + collapse([key_to_new[k] for k in sorted_keys]) + "]"
            for run in citation_runs(sorted_keys, label):
                p._element.append(run)
            pos = end
        if pos < len(text):
            for run in formatted_text_runs(text[pos:]):
                p._element.append(run)


def bib_first_runs(text: str) -> list:
    config = {"uncited": [], "omitted": [], "custom": []}
    instr = " ADDIN ZOTERO_BIBL " + json.dumps(config, ensure_ascii=False) + " CSL_BIBLIOGRAPHY "
    return [
        make_field_char("begin"),
        make_instr(instr),
        make_field_char("separate"),
        make_run(text, size_pt=BIB_SIZE_PT),
    ]


def bib_paragraph(text: str, begin: bool, end: bool):
    p = OxmlElement("w:p")
    ppr = OxmlElement("w:pPr")
    spacing = OxmlElement("w:spacing")
    spacing.set(qn("w:line"), "480")
    spacing.set(qn("w:lineRule"), "auto")
    spacing.set(qn("w:after"), "0")
    ppr.append(spacing)
    p.append(ppr)
    runs = bib_first_runs(text) if begin else [make_run(text, size_pt=BIB_SIZE_PT)]
    for run in runs:
        p.append(run)
    if end:
        p.append(make_field_char("end"))
    return p


def rebuild_references(doc: Document, ref_idx: int, ordered_keys: list[str]) -> None:
    paras = doc.paragraphs
    ref_el = paras[ref_idx]._element
    old_refs = list(paras[ref_idx + 1 :])
    for p in old_refs:
        p._element.getparent().remove(p._element)
    cursor = ref_el
    n = len(ordered_keys)
    for i, key in enumerate(ordered_keys, start=1):
        text = f"[{i}] {REFS_TEXT[key]}"
        elem = bib_paragraph(text, begin=(i == 1), end=(i == n))
        cursor.addnext(elem)
        cursor = elem


def inject_zotero_pref(docx_path: Path) -> None:
    pref_inner = (
        '<data data-version="3" zotero-version="7.0.11">'
        f'<session id="{uuid.uuid4().hex}"/>'
        '<style id="http://www.zotero.org/styles/vancouver" hasBibliography="1" bibliographyStyleHasBeenSet="1"/>'
        '<prefs>'
        '<pref name="fieldType" value="Field"/>'
        '<pref name="storeReferences" value="true"/>'
        '<pref name="automaticJournalAbbreviations" value="false"/>'
        '<pref name="noteType" value="0"/>'
        '</prefs>'
        '</data>'
    )
    pref_escaped = xml_escape(pref_inner, {"\"": "&quot;"})
    docvars = (
        '<w:docVars>'
        f'<w:docVar w:name="ZOTERO_PREF_1" w:val="{pref_escaped}"/>'
        '</w:docVars>'
    )
    tmp = docx_path.with_suffix(".tmp.docx")
    with zipfile.ZipFile(docx_path, "r") as zin:
        names = zin.namelist()
        settings = zin.read("word/settings.xml").decode("utf-8")
    settings = re.sub(r"<w:docVars>.*?</w:docVars>", "", settings, flags=re.DOTALL)
    settings = settings.replace("</w:settings>", docvars + "</w:settings>")
    with zipfile.ZipFile(docx_path, "r") as zin, zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
        for name in names:
            data = zin.read(name)
            if name == "word/settings.xml":
                data = settings.encode("utf-8")
            zout.writestr(name, data)
    shutil.move(str(tmp), str(docx_path))


def main() -> None:
    if not PRE_ZOTERO.exists():
        raise FileNotFoundError(PRE_ZOTERO)
    shutil.copy2(PRE_ZOTERO, DOCX_PATH)
    doc = Document(str(DOCX_PATH))
    ref_idx = find_heading_index(doc, "References")
    if ref_idx is None:
        raise RuntimeError("References heading not found")
    body = doc.paragraphs[:ref_idx]
    order = first_appearance_order(body)
    missing = [key for key in REFS_TEXT if key not in order]
    if missing:
        raise RuntimeError(f"References defined but not cited: {missing}")
    key_to_new = {key: i + 1 for i, key in enumerate(order)}
    replace_citations(body, key_to_new)
    rebuild_references(doc, ref_idx, order)
    doc.save(str(DOCX_PATH))
    inject_zotero_pref(DOCX_PATH)

    with zipfile.ZipFile(DOCX_PATH) as z:
        body_xml = z.read("word/document.xml").decode("utf-8")
        settings_xml = z.read("word/settings.xml").decode("utf-8")
    begin = body_xml.count('w:fldCharType="begin"')
    sep = body_xml.count('w:fldCharType="separate"')
    end = body_xml.count('w:fldCharType="end"')
    print("Citation order:")
    for i, key in enumerate(order, 1):
        print(f"  [{i}] {key}")
    print("ZOTERO_ITEM CSL_CITATION", body_xml.count("ZOTERO_ITEM CSL_CITATION"))
    print("ZOTERO_BIBL", body_xml.count("ZOTERO_BIBL"))
    print("ZOTERO_PREF_1", settings_xml.count("ZOTERO_PREF_1"))
    print("field parity", begin, sep, end)
    assert begin == sep == end
    assert body_xml.count("ZOTERO_ITEM CSL_CITATION") > 0
    assert body_xml.count("ZOTERO_BIBL") == 1
    assert settings_xml.count("ZOTERO_PREF_1") == 1
    print(DOCX_PATH)


if __name__ == "__main__":
    main()
