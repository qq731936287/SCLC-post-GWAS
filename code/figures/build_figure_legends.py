

import json

from pathlib import Path

from docx import Document

from docx.enum.text import WD_LINE_SPACING

from docx.oxml.ns import qn

from docx.shared import Pt





def set_font(run, italic=False, bold=False):

    run.font.name = "Times New Roman"

    run._element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")

    run.font.size = Pt(11)

    run.italic = italic

    run.bold = bold





def add_rich_paragraph(doc, blocks):

    para = doc.add_paragraph()

    fmt = para.paragraph_format

    fmt.line_spacing_rule = WD_LINE_SPACING.ONE_POINT_FIVE

    for block in blocks:

        run = para.add_run(block["text"])

        set_font(run, italic=block.get("italic", False), bold=block.get("bold", False))

    return para





def main():

    base = Path("/Volumes/Lenovo K122/SCLC/figures")

    spec = json.loads((base / "Figure_Legends_spec.json").read_text())

    doc = Document()

    for item in spec:

      blocks = [{"text": f"Figure {item['figure']}. ", "bold": True}]

      blocks.extend(item["blocks"])

      add_rich_paragraph(doc, blocks)

      doc.add_paragraph("")



    table_titles_path = base / "Supplementary_Table_Titles.json"

    if table_titles_path.exists():

      table_titles = json.loads(table_titles_path.read_text())

      blocks = [{"text": "Supplementary Table Titles", "bold": True}]

      add_rich_paragraph(doc, blocks)

      doc.add_paragraph("")

      for item in table_titles:

        blocks = [{"text": f"{item['table']}. ", "bold": True}, {"text": item["title"].replace(f"{item['table']}. ", "", 1)}]

        add_rich_paragraph(doc, blocks)

        doc.add_paragraph("")

    doc.save(base / "Figure_Legends.docx")





if __name__ == "__main__":

    main()
