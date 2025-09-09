#!/usr/bin/env python3
"""
summarize_rt_table.py

Scan result summary files (results_angles/*_summary.txt) and produce a table:
| System | 50-70 RT [95% CI] (ps) | 100-120 RT [95% CI] (ps) | 120-140 ... | 150-170 ... |

Assumptions:
- Each *_summary.txt contains at least:
    mean_tau_ps     : <float>
  Optionally (recommended):
    mean_tau_95CI_ps: [<lo>, <hi>]
  Optionally:
    angle_low       : <float>
    angle_high      : <float>

- If angle_low/high are missing, the angle window is inferred from the filename
  by searching for tokens like '50_70', '100_120', etc.

- System name is derived from the filename prefix BEFORE the angle token.
  Simple prettifying rules convert '1bar' -> '1 bar' and '3kbar' -> '3 kbar'.

Outputs:
- results_angles/rt_table.md  (Markdown table)
- results_angles/rt_table.csv (CSV with same info)
"""

from pathlib import Path
import re
import csv
from typing import Dict, Tuple, Optional

ANGLE_KEYS = [
    (50, 70),
    (100, 120),
    (120, 140),
    (150, 170),
]
ANGLE_HEADERS = {
    (50,70):   "50-70 RT [95% CI] (ps)",
    (100,120): "100-120 RT [95% CI] (ps)",
    (120,140): "120-140 RT [95% CI] (ps)",
    (150,170): "150-170 RT [95% CI] (ps)",
}

def parse_summary(path: Path) -> Dict[str, str]:
    data: Dict[str, str] = {}
    txt = path.read_text(errors="ignore")
    for line in txt.splitlines():
        if ":" not in line:
            continue
        k, v = line.split(":", 1)
        key = k.strip().replace(" ", "_")
        data[key] = v.strip()
    return data

def extract_angle_window(summary_dict: Dict[str, str], fname: str) -> Optional[Tuple[int,int]]:
    # First try explicit fields
    try:
        lo = float(summary_dict.get("angle_low", ""))
        hi = float(summary_dict.get("angle_high", ""))
        # round to nearest 5 and cast to int for matching canonical sets
        lo_i = int(round(lo / 5.0) * 5)
        hi_i = int(round(hi / 5.0) * 5)
        if (lo_i, hi_i) in ANGLE_HEADERS:
            return (lo_i, hi_i)
        else:
            return (int(round(lo)), int(round(hi)))
    except Exception:
        pass
    # Fallback: infer from filename tokens like 50_70 or 50-70
    m = re.search(r'(\d{2,3})[_\-](\d{2,3})', fname)
    if m:
        a, b = int(m.group(1)), int(m.group(2))
        # snap to nearest of our four keys if close
        best = None
        best_err = 999
        for (lo, hi) in ANGLE_KEYS:
            err = abs(a-lo) + abs(b-hi)
            if err < best_err:
                best = (lo, hi); best_err = err
        return best
    return None

def prettify_system_name(stem: str, angle_win: Tuple[int,int]) -> str:
    """Take filename stem and drop the angle token + prettify tokens like 1bar -> 1 bar."""
    s = stem
    # remove trailing angle token occurrences
    lo, hi = angle_win
    for token in [f"{lo}_{hi}", f"{lo}-{hi}"]:
        if s.endswith(token):
            s = s[:-(len(token))].rstrip("_-")
    # common tokens to spaces
    s = s.replace("1bar", "1 bar").replace("3kbar", "3 kbar")
    # also replace 'tetra', 'icosa', 'ang' prefixes if they linger
    s = s.replace("tetra", "").replace("icosa", "").replace("ang", "")
    # collapse multiple separators/underscores
    s = re.sub(r'[_\-]+', ' ', s).strip()
    # title-case modestly (but keep 'kbar' lower)
    s = re.sub(r'\bkbar\b', 'kbar', s, flags=re.IGNORECASE)
    return s if s else "Unknown"

def format_cell(mean_str: str, ci_str: Optional[str]) -> str:
    try:
        mean = float(mean_str)
        if ci_str:
            m = re.match(r'\[(.*?),(.*?)\]', ci_str.replace(" ", ""))
            if m:
                lo, hi = float(m.group(1)), float(m.group(2))
                return f"{mean:.2f} [{lo:.2f}, {hi:.2f}]"
        # if no CI field, just mean
        return f"{mean:.2f}"
    except Exception:
        return mean_str

def main():
    base = Path("results_angles")
    files = sorted(base.glob("*_summary.txt"))
    if not files:
        print("No *_summary.txt files found under results_angles/")
        return

    # Gather rows keyed by system, with angle columns
    table: Dict[str, Dict[Tuple[int,int], str]] = {}
    systems_order = []
    for f in files:
        d = parse_summary(f)
        angle = extract_angle_window(d, f.stem)
        if not angle:
            # skip files we can't place
            continue
        mean = d.get("mean_tau_ps", d.get("mean_ps", ""))
        ci   = d.get("mean_tau_95CI_ps", None)
        cell = format_cell(mean, ci)

        system = prettify_system_name(f.stem.replace("_summary",""), angle)
        if system not in table:
            table[system] = {}
            systems_order.append(system)
        table[system][angle] = cell

    # Write Markdown + CSV
    md_path = base / "rt_table.md"
    csv_path = base / "rt_table.csv"

    headers = ["System"] + [ANGLE_HEADERS[a] for a in ANGLE_KEYS]
    # Markdown
    with md_path.open("w") as md:
        md.write("| " + " | ".join(headers) + " |\n")
        md.write("| " + " | ".join(["-"*len(h) for h in headers]) + " |\n")
        for sys in systems_order:
            row = [sys]
            for a in ANGLE_KEYS:
                row.append(table.get(sys, {}).get(a, "—"))
            md.write("| " + " | ".join(row) + " |\n")

    # CSV
    with csv_path.open("w", newline="") as cf:
        w = csv.writer(cf)
        w.writerow(headers)
        for sys in systems_order:
            row = [sys] + [table.get(sys, {}).get(a, "") for a in ANGLE_KEYS]
            w.writerow(row)

    print(f"Wrote {md_path}")
    print(f"Wrote {csv_path}")

if __name__ == "__main__":
    main()
