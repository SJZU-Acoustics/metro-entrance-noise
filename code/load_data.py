#!/usr/bin/env python3
"""Single data entry: extract the analysis tables from the Mendeley Data workbook.

Reads   data/Shenyang_metro_entrance_integrated_data.xlsx
Writes  intermediate/clean/<table>.csv  for the tables the analysis reads

Each cell is written exactly as the workbook stores it (integers without a
decimal point, other numbers in their shortest round-trip form, blanks empty),
so every module re-infers column types from the CSV exactly as the working
pipeline did from its own clean tables.
"""
from __future__ import annotations

import csv
import datetime as dt
import sys
from pathlib import Path

import openpyxl

ROOT = Path(__file__).resolve().parents[1]
XLSX = ROOT / "data" / "Shenyang_metro_entrance_integrated_data.xlsx"
OUT = ROOT / "intermediate" / "clean"

# workbook sheet -> clean-table file name the analysis modules read
SHEETS = {
    "recording_dates": "recording_dates.csv",
    "weekday_activity": "weekday_activity.csv",
    "matched_activity": "matched_activity.csv",
    "station_master": "station_master.csv",
    "station_hour_panel": "station_hour_panel.csv",
    "noise_metrics_station": "noise_metrics_station.csv",

}


def cell_text(v) -> str:
    if v is None:
        return ""
    if isinstance(v, bool):
        return str(v)
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        return repr(v)
    if isinstance(v, dt.datetime):
        return v.strftime("%Y-%m-%d") if (v.hour, v.minute, v.second) == (0, 0, 0) else v.isoformat(sep=" ")
    if isinstance(v, dt.date):
        return v.isoformat()
    return str(v)


def main() -> None:
    if not XLSX.exists():
        sys.exit(f"Missing workbook: {XLSX}\nSee data/README.md for the required version.")
    OUT.mkdir(parents=True, exist_ok=True)
    wb = openpyxl.load_workbook(XLSX, read_only=True, data_only=True)
    SHEETS.update({"validation_clips":"../validation_clips.csv", "collocation_pairs":"../collocation_pairs.csv"})
    missing = sorted(set(SHEETS) - set(wb.sheetnames))
    if missing:
        wb.close()
        sys.exit(
            "This analysis needs the revised 11-sheet workbook. "
            f"Missing sheets: {', '.join(missing)}. "
            "For Mendeley Data version 2 use commit 6804786. See data/README.md."
        )
    for sheet, fname in SHEETS.items():
        ws = wb[sheet]
        rows = ws.iter_rows(values_only=True)
        header = [cell_text(c) for c in next(rows)]
        n = 0
        with open(OUT / fname, "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(header)
            for r in rows:
                if all(c is None for c in r):
                    continue
                w.writerow([cell_text(c) for c in r])
                n += 1
        print(f"  {sheet:24s} -> intermediate/clean/{fname}  ({n} rows x {len(header)} cols)")
    wb.close()


if __name__ == "__main__":
    main()
