

from __future__ import annotations



from pathlib import Path



import pandas as pd

from openpyxl import Workbook

from openpyxl.styles import Alignment, Border, Font, PatternFill, Side

from openpyxl.utils import get_column_letter





FIG_DIR = Path("/Volumes/Lenovo K122/SCLC/figures")

EXPORT_DIR = FIG_DIR / "Figure_3_selection_exports"

OUT_XLSX = FIG_DIR / "Figure_3_selection_details.xlsx"



SHEETS = [

    ("Overview", "Figure 3 selection overview"),

    ("Displayed_loci", "Loci displayed in Figure 3"),

    ("Candidate_pool", "Annotated candidate pool before final Figure 3 selection"),

    ("Convergent_ranked", "Ranking table for convergent loci"),

    ("Function_ranked", "Ranking table for function-rich loci"),

    ("Priority_ranked", "Ranking table for prediction-priority loci"),

]





def load_table(name: str) -> pd.DataFrame:

    path = EXPORT_DIR / f"{name}.tsv"

    if not path.exists():

        raise FileNotFoundError(f"Missing export TSV: {path}")

    return pd.read_csv(path, sep="\t")





def set_widths(ws, df: pd.DataFrame):

    for idx, col_name in enumerate(df.columns, start=1):

        letter = get_column_letter(idx)

        name_len = len(str(col_name))

        if name_len <= 8:

            width = 12

        elif name_len <= 16:

            width = 18

        elif name_len <= 24:

            width = 24

        else:

            width = 32

        ws.column_dimensions[letter].width = width





def write_sheet(wb: Workbook, sheet_name: str, title: str, df: pd.DataFrame):

    ws = wb.create_sheet(sheet_name)

    title_fill = PatternFill("solid", fgColor="F2F2F2")

    header_fill = PatternFill("solid", fgColor="D9E2F3")

    thin = Side(style="thin", color="BFBFBF")



    ws["A1"] = title

    ws["A1"].font = Font(name="Arial", size=12, bold=True)

    ws["A1"].fill = title_fill

    ws["A1"].alignment = Alignment(horizontal="center", vertical="center")

    ws.merge_cells(start_row=1, start_column=1, end_row=1, end_column=max(1, df.shape[1]))



    header_row = 3

    for j, col in enumerate(df.columns, start=1):

        cell = ws.cell(row=header_row, column=j, value=col)

        cell.font = Font(name="Arial", size=10, bold=True)

        cell.fill = header_fill

        cell.alignment = Alignment(horizontal="center", vertical="center")

        cell.border = Border(bottom=thin)



    for i, row in enumerate(df.itertuples(index=False), start=header_row + 1):

        for j, value in enumerate(row, start=1):

            cell = ws.cell(row=i, column=j, value=value)

            cell.font = Font(name="Arial", size=10)

            cell.alignment = Alignment(horizontal="left", vertical="center")



    ws.freeze_panes = "A4"

    ws.auto_filter.ref = f"A3:{get_column_letter(max(1, df.shape[1]))}{max(header_row, df.shape[0] + header_row)}"

    set_widths(ws, df)





def main():

    wb = Workbook()

    wb.remove(wb.active)

    for name, title in SHEETS:

        write_sheet(wb, name, title, load_table(name))

    wb.save(OUT_XLSX)

    print(OUT_XLSX)





if __name__ == "__main__":

    main()
