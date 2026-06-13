

from __future__ import annotations



from pathlib import Path



from docx import Document

from docx.enum.text import WD_ALIGN_PARAGRAPH

from docx.oxml.ns import qn

from docx.shared import Pt





OUT_DIR = Path("/Volumes/Lenovo K122/SCLC/figures")

DOCX_PATH = OUT_DIR / "后续简单实验验证建议.docx"

TXT_PATH = OUT_DIR / "后续简单实验验证建议.txt"



TEXT = """后续简单实验验证设计

第一轮只做四个基因。阳性对照保留 CHRNA5 和 FLOT1。新增候选优先做 TMA16，再从 SLC39A11 和 SFTA2 里选一个。这样既有已知阳性，也有本研究新增候选，结构最干净。

细胞先用两株 SCLC 细胞系，再配一株正常肺上皮或支气管上皮细胞做参照。优先 H69 和 H82；如果手头没有，就从现有库里选两株表达条件稳定的 SCLC 细胞。第一步先做基础表达筛查，只保留在至少一株 SCLC 细胞里表达稳定的基因进入后续实验。

实验分两步。第一步做表达验证。未处理细胞直接做 qPCR，必要时补 western blot。第二步做功能验证。每个基因只做 siRNA knockdown，不要第一轮就上 CRISPR。分组保留 siNC、siCHRNA5、siFLOT1、siTMA16 和 siGeneB，其中 siGeneB 代表 SLC39A11 或 SFTA2。

时间线尽量简单。Day 0 铺板，Day 1 转染 siRNA，Day 2 做 qPCR 检查 knockdown 效率。随后在 24、48、72 小时做 CCK-8 或细胞计数；48 小时做 Annexin V/PI；克隆形成只给最强的一个新增候选基因做，不要全部铺开。

这一轮只保留三个 readout。第一个是 knockdown 效率，要求至少达到 60%。第二个是增殖，要求和 siNC 相比出现稳定下降。第三个是凋亡，要求和 siNC 相比出现稳定上升。只要新增候选里有一到两个基因在两次独立重复里方向一致，就足够进入下一轮。

第一轮不要做动物，不要做转录组，不要同时做太多基因，也不要一开始就铺过多机制指标。目标很简单，就是先证明本研究新增候选不是纯计算噪音，而是能在 SCLC 细胞里打出最基础的表型。

如果想最快形成一版可以写进论文的小验证结果，就按这个顺序推进：先做基础表达，再筛掉低表达基因；随后做 siRNA 预实验；最后只保留两个新增候选基因进入正式增殖和凋亡实验。"""





def set_font(run, size=10.5, bold=False):

    run.font.name = "宋体"

    run._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")

    run.font.size = Pt(size)

    run.bold = bold





def build_docx(text: str, path: Path) -> None:

    doc = Document()

    sec = doc.sections[0]

    sec.top_margin = Pt(42)

    sec.bottom_margin = Pt(42)

    sec.left_margin = Pt(54)

    sec.right_margin = Pt(54)



    blocks = [x.strip() for x in text.strip().split("\n\n") if x.strip()]



    title = doc.add_paragraph()

    title.alignment = WD_ALIGN_PARAGRAPH.CENTER

    run = title.add_run(blocks[0])

    set_font(run, size=14, bold=True)



    for block in blocks[1:]:

        p = doc.add_paragraph()

        p.paragraph_format.first_line_indent = Pt(21)

        p.paragraph_format.line_spacing = 1.35

        p.paragraph_format.space_after = Pt(4)

        run = p.add_run(block)

        set_font(run, size=10.5, bold=False)



    doc.save(path)





def main() -> None:

    OUT_DIR.mkdir(parents=True, exist_ok=True)

    TXT_PATH.write_text(TEXT + "\n", encoding="utf-8")

    build_docx(TEXT, DOCX_PATH)

    print(DOCX_PATH)

    print(TXT_PATH)





if __name__ == "__main__":

    main()
