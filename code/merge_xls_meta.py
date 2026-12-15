#!/usr/bin/env python3
import glob
import os
import sys
import xlrd
from openpyxl import Workbook


def format_cell(cell, datemode):
    if cell.ctype == xlrd.XL_CELL_EMPTY:
        return ""
    if cell.ctype == xlrd.XL_CELL_DATE:
        try:
            dt = xlrd.xldate_as_datetime(cell.value, datemode)
            return dt.strftime("%Y-%m-%d")
        except Exception:
            return str(cell.value)
    if cell.ctype == xlrd.XL_CELL_NUMBER:
        if float(cell.value).is_integer():
            return str(int(cell.value))
        return str(cell.value)
    return str(cell.value).replace("\t", " ").replace("\r", " ").replace("\n", " ").strip()


def main():
    if len(sys.argv) != 4:
        sys.exit("Usage: python merge_xls_meta.py <metadata_dir> <out_txt> <out_xlsx>")

    meta_dir, out_txt, out_xlsx = sys.argv[1:4]
    xls_files = sorted(glob.glob(os.path.join(meta_dir, "*.xls")))
    if not xls_files:
        sys.exit(f"Error: No .xls files found in {meta_dir}.")

    wb_out = Workbook(write_only=True)
    ws_out = wb_out.create_sheet(title="Metadata")

    header_written = False
    total_rows = 0
    shifted_fixed = 0

    with open(out_txt, "w", encoding="utf-8") as ftxt:
        for fp in xls_files:
            book = xlrd.open_workbook(fp)
            sheet = book.sheet_by_index(0)
            if sheet.nrows == 0:
                continue

            if not header_written:
                header = [format_cell(sheet.cell(0, c), book.datemode) for c in range(sheet.ncols)]
                ftxt.write("\t".join(header) + "\n")
                ws_out.append(header)
                header_written = True
                start_row = 1
            else:
                start_row = 1

            for r in range(start_row, sheet.nrows):
                row_vals = [format_cell(sheet.cell(r, c), book.datemode) for c in range(sheet.ncols)]
                if not any(row_vals):
                    continue

                # Fix left-shifted rows where the accession ID appears in column 0
                if row_vals[0].startswith("EPI_ISL_"):
                    row_vals = [""] + row_vals
                    shifted_fixed += 1

                ftxt.write("\t".join(row_vals) + "\n")
                ws_out.append(row_vals)
                total_rows += 1

    wb_out.save(out_xlsx)
    print(f"[Metadata] Merged {len(xls_files)} .xls file(s), wrote {total_rows} record(s) (fixed shifted rows: {shifted_fixed}).")
    print(f"[Metadata] Generated: {out_txt} and {out_xlsx}")


if __name__ == "__main__":
    main()
