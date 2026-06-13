#!/usr/bin/env python3
from __future__ import annotations

import shutil
import subprocess
import zipfile
from pathlib import Path

from lxml import etree


PROJECT = Path("/Volumes/Lenovo K122/SCLC")
DOCX = PROJECT / "output" / "manuscript" / "SCLC_post_GWAS_inherited_risk_architecture.docx"
BACKUP = PROJECT / "output" / "manuscript" / "SCLC_post_GWAS_inherited_risk_architecture.before_figure6_replace.docx"
FIGURE6_PDF = PROJECT / "output" / "FINAL_FIGURES_2026-05-11" / "manuscript_main" / "Figure_6_Geneformer_PerturbationLandscape.pdf"
EMBED_PNG = PROJECT / "output" / "manuscript" / "Figure_6_Geneformer_PerturbationLandscape.embed.png"

NS = {
    "w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main",
    "wp": "http://schemas.openxmlformats.org/drawingml/2006/wordprocessingDrawing",
    "a": "http://schemas.openxmlformats.org/drawingml/2006/main",
    "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
    "rel": "http://schemas.openxmlformats.org/package/2006/relationships",
    "pic": "http://schemas.openxmlformats.org/drawingml/2006/picture",
}


def render_pdf_to_png() -> None:
    if not FIGURE6_PDF.exists():
        raise FileNotFoundError(FIGURE6_PDF)
    prefix = EMBED_PNG.with_suffix("")
    subprocess.run(
        ["/opt/homebrew/bin/pdftoppm", "-r", "300", "-png", "-singlefile", str(FIGURE6_PDF), str(prefix)],
        check=True,
    )
    if not EMBED_PNG.exists():
        raise RuntimeError(f"Expected rendered PNG was not created: {EMBED_PNG}")


def png_size(path: Path) -> tuple[int, int]:
    from PIL import Image

    with Image.open(path) as img:
        return img.size


def replace_media_and_extent() -> None:
    shutil.copy2(DOCX, BACKUP)
    tmp = DOCX.with_suffix(".figure6-tmp.docx")
    width_px, height_px = png_size(EMBED_PNG)

    with zipfile.ZipFile(DOCX, "r") as zin:
        names = zin.namelist()
        rels = etree.fromstring(zin.read("word/_rels/document.xml.rels"))
        relmap = {rel.get("Id"): rel.get("Target") for rel in rels}
        document_xml = etree.fromstring(zin.read("word/document.xml"))

        figure6_rid = None
        for p in document_xml.xpath('.//w:p[.//a:blip]', namespaces=NS):
            embeds = p.xpath(".//a:blip/@r:embed", namespaces=NS)
            if not embeds:
                continue
            # In the manuscript, the Figure 6 image is the drawing immediately
            # preceding the Figure 6 legend and is rId13 -> media/image6.png.
            for rid in embeds:
                if relmap.get(rid) == "media/image6.png":
                    figure6_rid = rid
                    extent = p.xpath(".//wp:extent", namespaces=NS)[0]
                    cx = int(extent.get("cx"))
                    cy = round(cx * height_px / width_px)
                    extent.set("cy", str(cy))
                    for a_ext in p.xpath(".//pic:spPr/a:xfrm/a:ext", namespaces=NS):
                        a_ext.set("cx", str(cx))
                        a_ext.set("cy", str(cy))
                    break
            if figure6_rid:
                break
        if figure6_rid is None:
            raise RuntimeError("Could not find Figure 6 media relationship.")

        new_document_xml = etree.tostring(
            document_xml,
            xml_declaration=True,
            encoding="UTF-8",
            standalone=True,
        )

        with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as zout:
            for name in names:
                if name == "word/media/image6.png":
                    zout.write(EMBED_PNG, name)
                elif name == "word/document.xml":
                    zout.writestr(name, new_document_xml)
                else:
                    zout.writestr(name, zin.read(name))

    shutil.move(str(tmp), str(DOCX))


def verify() -> None:
    with zipfile.ZipFile(DOCX) as z:
        doc_xml = z.read("word/document.xml").decode("utf-8")
        settings_xml = z.read("word/settings.xml").decode("utf-8")
        image_size = len(z.read("word/media/image6.png"))
    print("replaced", DOCX)
    print("embedded_png", EMBED_PNG)
    print("image6.png bytes", image_size)
    print("ZOTERO_ITEM CSL_CITATION", doc_xml.count("ZOTERO_ITEM CSL_CITATION"))
    print("ZOTERO_BIBL", doc_xml.count("ZOTERO_BIBL"))
    print("ZOTERO_PREF_1", settings_xml.count("ZOTERO_PREF_1"))
    print(
        "field parity",
        doc_xml.count('w:fldCharType="begin"'),
        doc_xml.count('w:fldCharType="separate"'),
        doc_xml.count('w:fldCharType="end"'),
    )


def main() -> None:
    render_pdf_to_png()
    replace_media_and_extent()
    verify()


if __name__ == "__main__":
    main()
