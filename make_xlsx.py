#!/usr/bin/env python3
"""Write the Supplementary Tables as formatted .xlsx files (Arial, title and legend above, notes below)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import SUPP_INPUT, TREE_INPUT, BUILD
import os, sys
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

OUT = os.path.join(BUILD, "xlsx")
os.makedirs(OUT, exist_ok=True)
F = "Arial"
HEAD_FILL = PatternFill("solid", fgColor="E7ECF2")
THIN = Side(style="thin", color="9AA5B1")


def sheet(ws, title, legend, df, notes, widths=None):
    ncol = len(df.columns)
    ws["A1"] = title
    ws["A1"].font = Font(name=F, bold=True, size=12)
    ws["A2"] = legend
    ws["A2"].font = Font(name=F, size=10)
    ws["A2"].alignment = Alignment(wrap_text=True, vertical="top")
    ws.merge_cells(start_row=2, start_column=1, end_row=2, end_column=max(ncol, 1))
    ws.row_dimensions[2].height = max(30, 15 * (len(legend) // 180 + 1))
    hr = 4
    for j, c in enumerate(df.columns, 1):
        cell = ws.cell(row=hr, column=j, value=c)
        cell.font = Font(name=F, bold=True, size=10)
        cell.fill = HEAD_FILL
        cell.alignment = Alignment(wrap_text=True, vertical="top")
        cell.border = Border(bottom=THIN, top=THIN)
    for i, row in enumerate(df.itertuples(index=False), hr + 1):
        for j, v in enumerate(row, 1):
            if isinstance(v, float) and pd.isna(v): v = None
            cell = ws.cell(row=i, column=j, value=v)
            cell.font = Font(name=F, size=10)
            cell.alignment = Alignment(vertical="top", wrap_text=isinstance(v, str) and len(v) > 40)
    r = hr + len(df) + 2
    for n in notes:
        ws.cell(row=r, column=1, value=n).font = Font(name=F, size=9, italic=False)
        ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=max(ncol, 1))
        ws.cell(row=r, column=1).alignment = Alignment(wrap_text=True, vertical="top")
        ws.row_dimensions[r].height = max(15, 13 * (len(n) // 170 + 1))
        r += 1
    for j, c in enumerate(df.columns, 1):
        if widths and c in widths: w = widths[c]
        else:
            vals = [len(str(c))] + [len(str(x)) for x in df[c].head(400)]
            w = min(max(10, int(sorted(vals)[int(len(vals) * 0.9)] * 1.1) + 2), 60)
        ws.column_dimensions[get_column_letter(j)].width = w
    ws.freeze_panes = ws.cell(row=hr + 1, column=1)
    ws.auto_filter.ref = f"A{hr}:{get_column_letter(ncol)}{hr + len(df)}"
    ws.sheet_view.showGridLines = False


def book(fname, parts):
    wb = Workbook()
    wb.remove(wb.active)
    for name, title, legend, df, notes in parts:
        sheet(wb.create_sheet(name[:31]), title, legend, df, notes)
    p = os.path.join(OUT, fname)
    wb.save(p)
    return p
