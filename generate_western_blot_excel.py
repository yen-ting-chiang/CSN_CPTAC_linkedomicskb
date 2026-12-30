#!/usr/bin/env python3
"""
Generate "western blot quantification barplot.xlsx" directly from
"western blot quantification.xlsx" using pure Python standard library.

Features:
- Reads all raw densitometry values verbatim from "western blot quantification.xlsx"
  (sheets: "replicate 1", "replicate 2", "replicate 3"). Zero hardcoded values.
- Builds a clean, publication-grade multi-sheet Excel workbook containing:
    1. Raw_Data         : Raw band intensities for all 3 biological replicates.
    2. Normalization    : Live Excel formulas for Step 1 (Target / beta-actin)
                          and Step 2 (Relative expression normalized to shCtrl = 1.0).
    3. Summary_and_Stats: Per-protein summary tables and a consolidated master
                          table using live Excel formulas (AVERAGE, STDEV, SQRT,
                          COUNT, TTEST, IF) for Fold Change, SD, SEM, t-statistic,
                          two-tailed p-value vs. shCtrl, and significance stars.
    4. Barplots         : Five separate native Excel column/bar charts (one per
                          target protein: COPS7A, COPS7B, E-cadherin, Snail,
                          Vimentin) with native Excel SD error bars linked
                          directly to Summary_and_Stats, plus a formula-linked
                          statistical reference table.
"""

from __future__ import annotations

import math
import os
import re
import statistics
import zipfile
import xml.etree.ElementTree as ET
from xml.sax.saxutils import escape

# ==============================================================================
# Configuration
# ==============================================================================

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
INPUT_XLSX = os.path.join(BASE_DIR, "western blot quantification.xlsx")
OUTPUT_XLSX = os.path.join(BASE_DIR, "western blot quantification barplot.xlsx")

REPLICATE_SHEETS = ["replicate 1", "replicate 2", "replicate 3"]
TARGET_PROTEINS = ["COPS7A", "COPS7B", "E-cadherin", "Snail", "Vimentin"]
LOADING_CONTROL = "β-actin"
ALL_PROTEINS = TARGET_PROTEINS + [LOADING_CONTROL]

# Raw headers in input xlsx -> clean publication display labels matching Figure 4G
CONDITION_MAP = [
    ("shCtrl", "shCtrl"),
    ("shCOPS7A#1", "shCOPS7A #1"),
    ("shCOPS7A#2", "shCOPS7A #2"),
    ("shCOPS7B#1", "shCOPS7B #1"),
    ("shCOPS7B#2", "shCOPS7B #2"),
]
RAW_CONDITIONS = [c[0] for c in CONDITION_MAP]
DISPLAY_CONDITIONS = [c[1] for c in CONDITION_MAP]

# MCP-matched colorblind-accessible bar colors (RGB hex without '#')
BAR_FILL_COLORS = ["8C96A0", "5B9BD5", "2B6CB0", "E5738A", "C03954"]
BAR_LINE_COLORS = ["4D565F", "2E6DA4", "1A497D", "B8425B", "8E1F36"]

# ==============================================================================
# 1. Read Raw Data Directly from "western blot quantification.xlsx"
# ==============================================================================


def col_letters_to_index(letters: str) -> int:
    idx = 0
    for ch in letters:
        idx = idx * 26 + (ord(ch.upper()) - ord("A") + 1)
    return idx


def index_to_col_letters(idx: int) -> str:
    chars = []
    while idx > 0:
        idx, rem = divmod(idx - 1, 26)
        chars.append(chr(ord("A") + rem))
    return "".join(reversed(chars))


def read_input_workbook(xlsx_path: str) -> dict[str, dict[str, dict[str, float]]]:
    """Read raw densitometry intensities verbatim from the source .xlsx workbook."""
    if not os.path.exists(xlsx_path):
        raise FileNotFoundError(f"Input workbook not found: {xlsx_path}")

    ns = {"main": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    rel_ns = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"

    with zipfile.ZipFile(xlsx_path, "r") as zf:
        # Load shared strings
        shared_strings: list[str] = []
        if "xl/sharedStrings.xml" in zf.namelist():
            sst_root = ET.fromstring(zf.read("xl/sharedStrings.xml"))
            for si in sst_root.findall("main:si", ns):
                text = "".join(t.text or "" for t in si.findall(".//main:t", ns))
                shared_strings.append(text)

        # Map sheet names to target XML paths
        wb_root = ET.fromstring(zf.read("xl/workbook.xml"))
        rels_root = ET.fromstring(zf.read("xl/_rels/workbook.xml.rels"))
        rid_to_target = {}
        for rel in rels_root:
            rid_to_target[rel.attrib["Id"]] = rel.attrib["Target"]

        sheet_to_path: dict[str, str] = {}
        for sh in wb_root.findall(".//main:sheets/main:sheet", ns):
            name = sh.attrib["name"]
            rid = sh.attrib[rel_ns]
            target = rid_to_target[rid].lstrip("/")
            if not target.startswith("xl/"):
                target = "xl/" + target
            sheet_to_path[name] = target

        data: dict[str, dict[str, dict[str, float]]] = {}
        for sheet_name in REPLICATE_SHEETS:
            if sheet_name not in sheet_to_path:
                raise ValueError(f"Expected sheet '{sheet_name}' not found in {xlsx_path}")
            ws_root = ET.fromstring(zf.read(sheet_to_path[sheet_name]))

            grid: dict[int, dict[int, str | float]] = {}
            for row_el in ws_root.findall(".//main:sheetData/main:row", ns):
                r_idx = int(row_el.attrib["r"])
                grid[r_idx] = {}
                for c_el in row_el.findall("main:c", ns):
                    ref = c_el.attrib["r"]
                    m = re.match(r"^([A-Z]+)(\d+)$", ref)
                    if not m:
                        continue
                    c_idx = col_letters_to_index(m.group(1))
                    ctype = c_el.attrib.get("t", "")
                    v_el = c_el.find("main:v", ns)
                    if v_el is None or v_el.text is None:
                        continue
                    if ctype == "s":
                        grid[r_idx][c_idx] = shared_strings[int(v_el.text)].strip()
                    elif ctype == "str":
                        grid[r_idx][c_idx] = v_el.text.strip()
                    else:
                        grid[r_idx][c_idx] = float(v_el.text)

            # Parse column headers (Row 1)
            header_row = grid.get(1, {})
            cond_cols: dict[str, int] = {}
            for c_idx, val in header_row.items():
                if isinstance(val, str) and val:
                    cond_cols[val.strip()] = c_idx

            for raw_cond in RAW_CONDITIONS:
                if raw_cond not in cond_cols:
                    raise ValueError(
                        f"Missing condition '{raw_cond}' in sheet '{sheet_name}'. "
                        f"Found headers: {list(cond_cols.keys())}"
                    )

            # Parse protein rows
            sheet_dict: dict[str, dict[str, float]] = {}
            for r_idx in sorted(grid.keys()):
                if r_idx == 1:
                    continue
                row_vals = grid[r_idx]
                prot_name = row_vals.get(1)
                if not isinstance(prot_name, str) or not prot_name:
                    continue
                prot_name = prot_name.strip()
                sheet_dict[prot_name] = {}
                for raw_cond in RAW_CONDITIONS:
                    c_idx = cond_cols[raw_cond]
                    val = row_vals.get(c_idx)
                    if not isinstance(val, (int, float)):
                        raise ValueError(
                            f"Non-numeric value for {sheet_name} / {prot_name} / {raw_cond}: {val!r}"
                        )
                    sheet_dict[prot_name][raw_cond] = float(val)

            for prot in ALL_PROTEINS:
                if prot not in sheet_dict:
                    raise ValueError(f"Missing protein '{prot}' in sheet '{sheet_name}'")

            data[sheet_name] = sheet_dict

    return data


# ==============================================================================
# 2. Exact Statistical Helper (for OOXML cached values matching Excel formulas)
# ==============================================================================


def two_tailed_t_pvalue(t_stat: float, df: int) -> float:
    """
    Exact two-tailed p-value for Student's t distribution with integer df >= 1.
    For df = 2, the exact closed-form CDF yields:
        p = 1 - |t| / sqrt(t^2 + 2)
    General integer df uses exact regularized incomplete beta recursion/series.
    """
    t = abs(t_stat)
    if df == 2:
        return 1.0 - t / math.sqrt(t * t + 2.0)
    if df == 1:
        return 1.0 - (2.0 / math.pi) * math.atan(t)
    # General regularized incomplete beta I_x(df/2, 1/2) where x = df / (df + t^2)
    x = df / (df + t * t)
    return _reg_inc_beta(df / 2.0, 0.5, x)


def _reg_inc_beta(a: float, b: float, x: float) -> float:
    """Lentz continued fraction for regularized incomplete beta I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    ln_bt = (
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log(1.0 - x)
    )
    bt = math.exp(ln_bt)
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def _betacf(a: float, b: float, x: float) -> float:
    max_iter = 200
    eps = 3.0e-15
    fpmin = 1.0e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def sig_stars(p: float) -> str:
    if p < 0.001:
        return "***"
    if p < 0.01:
        return "**"
    if p < 0.05:
        return "*"
    return "ns"


def compute_cached_values(raw: dict[str, dict[str, dict[str, float]]]):
    """Compute exact Step 1, Step 2, and summary stats solely for XML <v> caches."""
    step1 = {}
    step2 = {}
    for rep in REPLICATE_SHEETS:
        step1[rep] = {}
        step2[rep] = {}
        for prot in TARGET_PROTEINS:
            step1[rep][prot] = {}
            for cond in RAW_CONDITIONS:
                step1[rep][prot][cond] = raw[rep][prot][cond] / raw[rep][LOADING_CONTROL][cond]
            ctrl_ratio = step1[rep][prot]["shCtrl"]
            step2[rep][prot] = {}
            for cond in RAW_CONDITIONS:
                step2[rep][prot][cond] = step1[rep][prot][cond] / ctrl_ratio

    stats = {}
    for prot in TARGET_PROTEINS:
        stats[prot] = {}
        for cond in RAW_CONDITIONS:
            vals = [step2[rep][prot][cond] for rep in REPLICATE_SHEETS]
            mean_v = statistics.mean(vals)
            sd_v = statistics.stdev(vals)
            sem_v = sd_v / math.sqrt(len(vals))
            if cond == "shCtrl":
                t_val = None
                p_val = None
                sig = "Ref"
            else:
                t_val = (mean_v - 1.0) / sem_v
                p_val = two_tailed_t_pvalue(t_val, len(vals) - 1)
                sig = sig_stars(p_val)
            stats[prot][cond] = {
                "reps": vals,
                "mean": mean_v,
                "sd": sd_v,
                "sem": sem_v,
                "sd_lower_capped": min(mean_v, sd_v),
                "t_stat": t_val,
                "p_val": p_val,
                "sig": sig,
            }
    return step1, step2, stats


# ==============================================================================
# 3. Minimal, Spec-Compliant OOXML Workbook Builder
# ==============================================================================


class SheetBuilder:
    def __init__(self, name: str):
        self.name = name
        self.cells: dict[tuple[int, int], dict] = {}
        self.merges: list[str] = []
        self.col_widths: dict[int, float] = {}
        self.row_heights: dict[int, float] = {}
        self.freeze_cell: str | None = None
        self.show_gridlines: bool = True
        self.drawing_rid: str | None = None

    def set_str(self, row: int, col: int, value: str, style: int = 0):
        self.cells[(row, col)] = {"kind": "str", "val": value, "style": style}

    def set_num(self, row: int, col: int, value: float, style: int = 0):
        self.cells[(row, col)] = {"kind": "num", "val": value, "style": style}

    def set_formula_num(
        self, row: int, col: int, formula: str, cached_val: float, style: int = 0
    ):
        self.cells[(row, col)] = {
            "kind": "f_num",
            "formula": formula,
            "val": cached_val,
            "style": style,
        }

    def set_formula_str(
        self, row: int, col: int, formula: str, cached_val: str, style: int = 0
    ):
        self.cells[(row, col)] = {
            "kind": "f_str",
            "formula": formula,
            "val": cached_val,
            "style": style,
        }

    def merge(self, cell_range: str):
        self.merges.append(cell_range)

    def to_xml(self) -> str:
        max_r = max((r for r, _ in self.cells), default=1)
        max_c = max((c for _, c in self.cells), default=1)
        dim_ref = f"A1:{index_to_col_letters(max_c)}{max_r}"

        # Sheet view
        grid_attr = ' showGridLines="0"' if not self.show_gridlines else ""
        if self.freeze_cell:
            m = re.match(r"^([A-Z]+)(\d+)$", self.freeze_cell)
            fc = col_letters_to_index(m.group(1))
            fr = int(m.group(2))
            x_split = f' xSplit="{fc - 1}"' if fc > 1 else ""
            y_split = f' ySplit="{fr - 1}"' if fr > 1 else ""
            active_pane = "bottomRight" if (fc > 1 and fr > 1) else ("bottomLeft" if fr > 1 else "topRight")
            view_xml = (
                f'<sheetViews><sheetView workbookViewId="0"{grid_attr}>'
                f'<pane{x_split}{y_split} topLeftCell="{self.freeze_cell}" '
                f'activePane="{active_pane}" state="frozen"/>'
                f'</sheetView></sheetViews>'
            )
        else:
            view_xml = f'<sheetViews><sheetView workbookViewId="0"{grid_attr}/></sheetViews>'

        # Column widths
        cols_xml = ""
        if self.col_widths:
            col_tags = []
            for c_idx in sorted(self.col_widths):
                w = self.col_widths[c_idx]
                col_tags.append(
                    f'<col min="{c_idx}" max="{c_idx}" width="{w:.2f}" customWidth="1"/>'
                )
            cols_xml = "<cols>" + "".join(col_tags) + "</cols>"

        # Rows
        rows_by_idx: dict[int, list[tuple[int, dict]]] = {}
        for (r, c), info in self.cells.items():
            rows_by_idx.setdefault(r, []).append((c, info))

        row_xml_parts = []
        for r in sorted(rows_by_idx):
            ht_attr = ""
            if r in self.row_heights:
                ht_attr = f' ht="{self.row_heights[r]:.1f}" customHeight="1"'
            c_parts = []
            for c, info in sorted(rows_by_idx[r], key=lambda x: x[0]):
                ref = f"{index_to_col_letters(c)}{r}"
                st = info["style"]
                kind = info["kind"]
                if kind == "str":
                    txt = escape(str(info["val"]))
                    c_parts.append(f'<c r="{ref}" s="{st}" t="inlineStr"><is><t>{txt}</t></is></c>')
                elif kind == "num":
                    c_parts.append(f'<c r="{ref}" s="{st}"><v>{info["val"]:.15g}</v></c>')
                elif kind == "f_num":
                    f_esc = escape(info["formula"])
                    c_parts.append(
                        f'<c r="{ref}" s="{st}"><f>{f_esc}</f><v>{info["val"]:.15g}</v></c>'
                    )
                elif kind == "f_str":
                    f_esc = escape(info["formula"])
                    v_esc = escape(str(info["val"]))
                    c_parts.append(
                        f'<c r="{ref}" s="{st}" t="str"><f>{f_esc}</f><v>{v_esc}</v></c>'
                    )
            row_xml_parts.append(f'<row r="{r}"{ht_attr}>' + "".join(c_parts) + "</row>")

        merge_xml = ""
        if self.merges:
            m_tags = "".join(f'<mergeCell ref="{rng}"/>' for rng in self.merges)
            merge_xml = f'<mergeCells count="{len(self.merges)}">{m_tags}</mergeCells>'

        drawing_xml = f'<drawing r:id="{self.drawing_rid}"/>' if self.drawing_rid else ""

        return (
            '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
            '<worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" '
            'xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">'
            f'<dimension ref="{dim_ref}"/>'
            f"{view_xml}"
            '<sheetFormatPr defaultRowHeight="16"/>'
            f"{cols_xml}"
            f'<sheetData>{"".join(row_xml_parts)}</sheetData>'
            f"{merge_xml}"
            '<pageMargins left="0.5" right="0.5" top="0.6" bottom="0.6" header="0.3" footer="0.3"/>'
            f"{drawing_xml}"
            "</worksheet>"
        )


def build_styles_xml() -> str:
    """
    Build clean Excel stylesheet (Arial/Calibri typography, navy headers,
    soft zebra fills, crisp borders, and appropriate numeric formats).

    Style index map (cellXfs):
      0 : Default body left
      1 : Title (14 pt bold navy)
      2 : Subtitle (9.5 pt italic muted gray)
      3 : Section Banner (10.5 pt bold white on deep navy #1F4E79)
      4 : Table Column Header (10 pt bold navy on soft steel #D9E2F3, centered)
      5 : Table Row Label Left (10 pt regular, thin border)
      6 : Table Row Label Bold Left (10 pt bold, soft blue-gray fill #EEF2F7)
      7 : Loading Control Row Label (10 pt bold italic, soft warm tint #FFF2CC)
      8 : Raw Number (0.000, right, thin border)
      9 : Raw Loading Control Number (0.000, right, warm tint #FFF2CC)
     10 : Ratio / Fold Change Number (0.000, right, thin border)
     11 : Mean Fold Change Bold (0.000, bold, soft blue tint #EBF3FA)
     12 : SD / SEM Number (0.000, right, thin border)
     13 : t-statistic Number (0.00, right, thin border)
     14 : p-value Number (0.0000, right, thin border)
     15 : Centered Text (Ref / Significance / Condition, thin border)
     16 : Significance Bold Centered (bold navy, soft tint #F2F6FC, thin border)
     17 : Note Box Header (10 pt bold navy, soft gray fill #F2F4F8)
     18 : Note Box Body (9.5 pt regular, wrap text, soft gray fill #F9FAFB)
     19 : Centered Text Light (10 pt muted italic, thin border — for "Ref")
     20 : Section Banner Accent (10.5 pt bold white on slate teal #2F5597)
     21 : Consolidated Header (10 pt bold white on #2B4C7E, centered, wrap)
     22 : Protein Label Bold Centered (10 pt bold, thin border)
    """
    return """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<styleSheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main">
  <numFmts count="3">
    <numFmt numFmtId="164" formatCode="0.000"/>
    <numFmt numFmtId="165" formatCode="0.00"/>
    <numFmt numFmtId="166" formatCode="0.0000"/>
  </numFmts>
  <fonts count="10">
    <font><sz val="10"/><color rgb="FF1F2937"/><name val="Arial"/></font>
    <font><b/><sz val="14"/><color rgb="FF1B365D"/><name val="Arial"/></font>
    <font><i/><sz val="9.5"/><color rgb="FF4B5563"/><name val="Arial"/></font>
    <font><b/><sz val="10.5"/><color rgb="FFFFFFFF"/><name val="Arial"/></font>
    <font><b/><sz val="10"/><color rgb="FF1B365D"/><name val="Arial"/></font>
    <font><b/><sz val="10"/><color rgb="FF111827"/><name val="Arial"/></font>
    <font><b/><i/><sz val="10"/><color rgb="FF7C4A03"/><name val="Arial"/></font>
    <font><b/><sz val="10"/><color rgb="FF1F4E79"/><name val="Arial"/></font>
    <font><i/><sz val="10"/><color rgb="FF6B7280"/><name val="Arial"/></font>
    <font><sz val="9.5"/><color rgb="FF374151"/><name val="Arial"/></font>
  </fonts>
  <fills count="10">
    <fill><patternFill patternType="none"/></fill>
    <fill><patternFill patternType="gray125"/></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FF1F4E79"/><bgColor indexed="64"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFD9E2F3"/><bgColor indexed="64"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFEEF2F7"/><bgColor indexed="64"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFFFF4D6"/><bgColor indexed="64"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFEBF3FA"/><bgColor indexed="64"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFF2F6FC"/><bgColor indexed="64"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FFF8FAFC"/><bgColor indexed="64"/></patternFill></fill>
    <fill><patternFill patternType="solid"><fgColor rgb="FF2B4C7E"/><bgColor indexed="64"/></patternFill></fill>
  </fills>
  <borders count="3">
    <border><left/><right/><top/><bottom/><diagonal/></border>
    <border>
      <left style="thin"><color rgb="FFD1D5DB"/></left>
      <right style="thin"><color rgb="FFD1D5DB"/></right>
      <top style="thin"><color rgb="FFD1D5DB"/></top>
      <bottom style="thin"><color rgb="FFD1D5DB"/></bottom>
      <diagonal/>
    </border>
    <border>
      <left style="thin"><color rgb="FFB6C2D1"/></left>
      <right style="thin"><color rgb="FFB6C2D1"/></right>
      <top style="medium"><color rgb="FF1F4E79"/></top>
      <bottom style="medium"><color rgb="FF1F4E79"/></bottom>
      <diagonal/>
    </border>
  </borders>
  <cellStyleXfs count="1">
    <xf numFmtId="0" fontId="0" fillId="0" borderId="0"/>
  </cellStyleXfs>
  <cellXfs count="23">
    <xf numFmtId="0" fontId="0" fillId="0" borderId="0" xfId="0"><alignment vertical="center"/></xf>
    <xf numFmtId="0" fontId="1" fillId="0" borderId="0" xfId="0" applyFont="1" applyAlignment="1"><alignment horizontal="left" vertical="center"/></xf>
    <xf numFmtId="0" fontId="2" fillId="0" borderId="0" xfId="0" applyFont="1" applyAlignment="1"><alignment horizontal="left" vertical="center" wrapText="1"/></xf>
    <xf numFmtId="0" fontId="3" fillId="2" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="left" vertical="center"/></xf>
    <xf numFmtId="0" fontId="4" fillId="3" borderId="2" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center" wrapText="1"/></xf>
    <xf numFmtId="0" fontId="0" fillId="0" borderId="1" xfId="0" applyFont="1" applyBorder="1" applyAlignment="1"><alignment horizontal="left" vertical="center"/></xf>
    <xf numFmtId="0" fontId="5" fillId="4" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="left" vertical="center"/></xf>
    <xf numFmtId="0" fontId="6" fillId="5" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="left" vertical="center"/></xf>
    <xf numFmtId="164" fontId="0" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="center"/></xf>
    <xf numFmtId="164" fontId="6" fillId="5" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="center"/></xf>
    <xf numFmtId="164" fontId="0" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="center"/></xf>
    <xf numFmtId="164" fontId="5" fillId="6" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="center"/></xf>
    <xf numFmtId="164" fontId="0" fillId="8" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="center"/></xf>
    <xf numFmtId="165" fontId="0" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="center"/></xf>
    <xf numFmtId="166" fontId="0" fillId="0" borderId="1" xfId="0" applyNumberFormat="1" applyFont="1" applyBorder="1" applyAlignment="1"><alignment horizontal="right" vertical="center"/></xf>
    <xf numFmtId="0" fontId="0" fillId="0" borderId="1" xfId="0" applyFont="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center"/></xf>
    <xf numFmtId="0" fontId="7" fillId="7" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center"/></xf>
    <xf numFmtId="0" fontId="4" fillId="4" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="left" vertical="center"/></xf>
    <xf numFmtId="0" fontId="9" fillId="8" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="left" vertical="center" wrapText="1"/></xf>
    <xf numFmtId="0" fontId="8" fillId="0" borderId="1" xfId="0" applyFont="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center"/></xf>
    <xf numFmtId="0" fontId="3" fillId="9" borderId="1" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="left" vertical="center"/></xf>
    <xf numFmtId="0" fontId="3" fillId="9" borderId="2" xfId="0" applyFont="1" applyFill="1" applyBorder="1" applyAlignment="1"><alignment horizontal="center" vertical="center" wrapText="1"/></xf>
    <xf numFmtId="0" fontId="5" fillId="0" borderId="1" xfId="0" applyFont="1" applyBorder="1" applyAlignment="1"><alignment horizontal="left" vertical="center"/></xf>
  </cellXfs>
  <cellStyles count="1">
    <cellStyle name="Normal" xfId="0" builtinId="0"/>
  </cellStyles>
</styleSheet>
"""


def build_bar_chart_xml(
    protein: str,
    cat_formula: str,
    val_formula: str,
    err_plus_formula: str,
    err_minus_formula: str,
    categories: list[str],
    means: list[float],
    sds: list[float],
    sds_lower: list[float],
) -> str:
    """
    Build a native Excel Clustered Column Chart (bar chart) XML with:
    - Individual MCP-matched per-bar fill & border colors (<c:dPt>)
    - Native custom SD error bars (<c:errBars>) linked directly to cell ranges
    - Clean y-axis starting at 0 with informative title
    - Cached string/numeric values so Excel and non-Excel previewers render cleanly
    """
    # Compute clean y-axis upper bound as an exact multiple of major_unit
    max_top = max(m + s for m, s in zip(means, sds))
    raw_max = max(1.35, max_top * 1.18)
    if raw_max <= 2.6:
        major_unit = 0.5
        y_max = math.ceil(raw_max / 0.5) * 0.5
    else:
        major_unit = 1.0
        y_max = math.ceil(raw_max / 1.0) * 1.0

    # Build category cache
    cat_pts = "".join(
        f'<c:pt idx="{i}"><c:v>{escape(cat)}</c:v></c:pt>'
        for i, cat in enumerate(categories)
    )
    # Build mean cache
    val_pts = "".join(
        f'<c:pt idx="{i}"><c:v>{v:.10g}</c:v></c:pt>' for i, v in enumerate(means)
    )
    # Build error bar caches
    plus_pts = "".join(
        f'<c:pt idx="{i}"><c:v>{v:.10g}</c:v></c:pt>' for i, v in enumerate(sds)
    )
    minus_pts = "".join(
        f'<c:pt idx="{i}"><c:v>{v:.10g}</c:v></c:pt>' for i, v in enumerate(sds_lower)
    )

    # Per-bar colors
    dpt_xml = []
    for i, (fill_hex, line_hex) in enumerate(zip(BAR_FILL_COLORS, BAR_LINE_COLORS)):
        dpt_xml.append(
            f'<c:dPt><c:idx val="{i}"/><c:bubble3D val="0"/>'
            f'<c:spPr><a:solidFill><a:srgbClr val="{fill_hex}"/></a:solidFill>'
            f'<a:ln w="9525"><a:solidFill><a:srgbClr val="{line_hex}"/></a:solidFill></a:ln>'
            f'</c:spPr></c:dPt>'
        )

    title_esc = escape(f"{protein} (SW-480)")
    yaxis_title = escape("Relative protein level (fold change vs. shCtrl)")

    return f"""<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<c:chartSpace xmlns:c="http://schemas.openxmlformats.org/drawingml/2006/chart"
              xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"
              xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">
  <c:roundedCorners val="0"/>
  <c:chart>
    <c:title>
      <c:tx>
        <c:rich>
          <a:bodyPr/>
          <a:lstStyle/>
          <a:p>
            <a:pPr><a:defRPr sz="1200" b="1"><a:solidFill><a:srgbClr val="1B365D"/></a:solidFill><a:latin typeface="Arial"/></a:defRPr></a:pPr>
            <a:r><a:rPr lang="en-US" sz="1200" b="1"><a:solidFill><a:srgbClr val="1B365D"/></a:solidFill><a:latin typeface="Arial"/></a:rPr><a:t>{title_esc}</a:t></a:r>
          </a:p>
        </c:rich>
      </c:tx>
      <c:overlay val="0"/>
    </c:title>
    <c:autoTitleDeleted val="0"/>
    <c:plotArea>
      <c:layout/>
      <c:barChart>
        <c:barDir val="col"/>
        <c:grouping val="clustered"/>
        <c:varyColors val="1"/>
        <c:ser>
          <c:idx val="0"/>
          <c:order val="0"/>
          <c:tx><c:v>{escape(protein)}</c:v></c:tx>
          {"".join(dpt_xml)}
          <c:errBars>
            <c:errDir val="y"/>
            <c:errBarType val="both"/>
            <c:errValType val="cust"/>
            <c:noEndCap val="0"/>
            <c:plus>
              <c:numRef>
                <c:f>{escape(err_plus_formula)}</c:f>
                <c:numCache>
                  <c:formatCode>0.000</c:formatCode>
                  <c:ptCount val="{len(sds)}"/>
                  {plus_pts}
                </c:numCache>
              </c:numRef>
            </c:plus>
            <c:minus>
              <c:numRef>
                <c:f>{escape(err_minus_formula)}</c:f>
                <c:numCache>
                  <c:formatCode>0.000</c:formatCode>
                  <c:ptCount val="{len(sds_lower)}"/>
                  {minus_pts}
                </c:numCache>
              </c:numRef>
            </c:minus>
            <c:spPr>
              <a:ln w="12700">
                <a:solidFill><a:srgbClr val="1F2937"/></a:solidFill>
              </a:ln>
            </c:spPr>
          </c:errBars>
          <c:cat>
            <c:strRef>
              <c:f>{escape(cat_formula)}</c:f>
              <c:strCache>
                <c:ptCount val="{len(categories)}"/>
                {cat_pts}
              </c:strCache>
            </c:strRef>
          </c:cat>
          <c:val>
            <c:numRef>
              <c:f>{escape(val_formula)}</c:f>
              <c:numCache>
                <c:formatCode>0.000</c:formatCode>
                <c:ptCount val="{len(means)}"/>
                {val_pts}
              </c:numCache>
            </c:numRef>
          </c:val>
        </c:ser>
        <c:gapWidth val="85"/>
        <c:axId val="1001"/>
        <c:axId val="1002"/>
      </c:barChart>
      <c:catAx>
        <c:axId val="1001"/>
        <c:scaling><c:orientation val="minMax"/></c:scaling>
        <c:delete val="0"/>
        <c:axPos val="b"/>
        <c:majorTickMark val="out"/>
        <c:minorTickMark val="none"/>
        <c:tickLblPos val="nextTo"/>
        <c:spPr>
          <a:ln w="9525"><a:solidFill><a:srgbClr val="374151"/></a:solidFill></a:ln>
        </c:spPr>
        <c:txPr>
          <a:bodyPr rot="-1800000" vert="horz"/>
          <a:lstStyle/>
          <a:p>
            <a:pPr><a:defRPr sz="850"><a:solidFill><a:srgbClr val="1F2937"/></a:solidFill><a:latin typeface="Arial"/></a:defRPr></a:pPr>
            <a:endParaRPr lang="en-US"/>
          </a:p>
        </c:txPr>
        <c:crossAx val="1002"/>
        <c:crosses val="autoZero"/>
        <c:auto val="1"/>
        <c:lblAlgn val="ctr"/>
        <c:lblOffset val="100"/>
      </c:catAx>
      <c:valAx>
        <c:axId val="1002"/>
        <c:scaling>
          <c:orientation val="minMax"/>
          <c:max val="{y_max:.4g}"/>
          <c:min val="0"/>
        </c:scaling>
        <c:delete val="0"/>
        <c:axPos val="l"/>
        <c:majorGridlines>
          <c:spPr>
            <a:ln w="6350">
              <a:solidFill><a:srgbClr val="E5E7EB"/></a:solidFill>
              <a:prstDash val="dash"/>
            </a:ln>
          </c:spPr>
        </c:majorGridlines>
        <c:title>
          <c:tx>
            <c:rich>
              <a:bodyPr rot="-5400000" vert="horz"/>
              <a:lstStyle/>
              <a:p>
                <a:pPr><a:defRPr sz="850" b="1"><a:solidFill><a:srgbClr val="374151"/></a:solidFill><a:latin typeface="Arial"/></a:defRPr></a:pPr>
                <a:r><a:rPr lang="en-US" sz="850" b="1"><a:solidFill><a:srgbClr val="374151"/></a:solidFill><a:latin typeface="Arial"/></a:rPr><a:t>{yaxis_title}</a:t></a:r>
              </a:p>
            </c:rich>
          </c:tx>
          <c:overlay val="0"/>
        </c:title>
        <c:numFmt formatCode="0.0" sourceLinked="0"/>
        <c:majorTickMark val="out"/>
        <c:minorTickMark val="none"/>
        <c:tickLblPos val="nextTo"/>
        <c:spPr>
          <a:ln w="9525"><a:solidFill><a:srgbClr val="374151"/></a:solidFill></a:ln>
        </c:spPr>
        <c:txPr>
          <a:bodyPr/>
          <a:lstStyle/>
          <a:p>
            <a:pPr><a:defRPr sz="850"><a:solidFill><a:srgbClr val="1F2937"/></a:solidFill><a:latin typeface="Arial"/></a:defRPr></a:pPr>
            <a:endParaRPr lang="en-US"/>
          </a:p>
        </c:txPr>
        <c:crossAx val="1001"/>
        <c:crosses val="autoZero"/>
        <c:crossBetween val="between"/>
        <c:majorUnit val="{major_unit:.4g}"/>
      </c:valAx>
      <c:spPr>
        <a:solidFill><a:srgbClr val="FFFFFF"/></a:solidFill>
        <a:ln><a:noFill/></a:ln>
      </c:spPr>
    </c:plotArea>
    <c:plotVisOnly val="1"/>
    <c:dispBlanksAs val="gap"/>
  </c:chart>
  <c:spPr>
    <a:solidFill><a:srgbClr val="FFFFFF"/></a:solidFill>
    <a:ln w="9525"><a:solidFill><a:srgbClr val="D1D5DB"/></a:solidFill></a:ln>
  </c:spPr>
</c:chartSpace>
"""


def build_drawing_xml(anchors: list[tuple[str, int, int, int, int]]) -> str:
    """Build xl/drawings/drawing1.xml anchoring the 5 charts (0-based col/row)."""
    parts = []
    for idx, (rid, c1, r1, c2, r2) in enumerate(anchors, start=1):
        parts.append(
            f"""  <xdr:twoCellAnchor>
    <xdr:from><xdr:col>{c1}</xdr:col><xdr:colOff>0</xdr:colOff><xdr:row>{r1}</xdr:row><xdr:rowOff>0</xdr:rowOff></xdr:from>
    <xdr:to><xdr:col>{c2}</xdr:col><xdr:colOff>0</xdr:colOff><xdr:row>{r2}</xdr:row><xdr:rowOff>0</xdr:rowOff></xdr:to>
    <xdr:graphicFrame macro="">
      <xdr:nvGraphicFramePr>
        <xdr:cNvPr id="{idx + 1}" name="Chart {idx}"/>
        <xdr:cNvGraphicFramePr/>
      </xdr:nvGraphicFramePr>
      <xdr:xfrm><a:off x="0" y="0"/><a:ext cx="0" cy="0"/></xdr:xfrm>
      <a:graphic>
        <a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/chart">
          <c:chart xmlns:c="http://schemas.openxmlformats.org/drawingml/2006/chart"
                   xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"
                   r:id="{rid}"/>
        </a:graphicData>
      </a:graphic>
    </xdr:graphicFrame>
    <xdr:clientData/>
  </xdr:twoCellAnchor>"""
        )

    return (
        '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>\n'
        '<xdr:wsDr xmlns:xdr="http://schemas.openxmlformats.org/drawingml/2006/spreadsheetDrawing" '
        'xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main">\n'
        + "\n".join(parts)
        + "\n</xdr:wsDr>\n"
    )


# ==============================================================================
# 4. Assemble All 4 Worksheets and Write the Output Workbook
# ==============================================================================


def generate_workbook():
    raw = read_input_workbook(INPUT_XLSX)
    step1, step2, stats = compute_cached_values(raw)

    # --------------------------------------------------------------------------
    # Sheet 1: Raw_Data
    # --------------------------------------------------------------------------
    ws_raw = SheetBuilder("Raw_Data")
    ws_raw.freeze_cell = "B6"
    ws_raw.col_widths = {1: 18, 2: 15, 3: 15, 4: 15, 5: 15, 6: 15}
    ws_raw.row_heights[1] = 24
    ws_raw.row_heights[2] = 28

    ws_raw.set_str(1, 1, "SW-480 Western Blot Raw Densitometry Intensities", style=1)
    ws_raw.merge("A1:F1")
    ws_raw.set_str(
        2,
        1,
        "Exact raw band intensities imported from western blot quantification.xlsx (3 independent biological replicates; loading control: β-actin).",
        style=2,
    )
    ws_raw.merge("A2:F2")

    raw_rep_start_rows = {}
    for rep_idx, rep_name in enumerate(REPLICATE_SHEETS):
        sr = 4 + rep_idx * 9  # 4, 13, 22
        raw_rep_start_rows[rep_name] = sr
        ws_raw.row_heights[sr] = 20
        ws_raw.row_heights[sr + 1] = 20

        rep_label = f"Replicate {rep_idx + 1} (Source sheet: '{rep_name}')"
        ws_raw.set_str(sr, 1, rep_label, style=3)
        ws_raw.merge(f"A{sr}:F{sr}")

        ws_raw.set_str(sr + 1, 1, "Protein", style=4)
        for c_offset, disp_cond in enumerate(DISPLAY_CONDITIONS):
            ws_raw.set_str(sr + 1, 2 + c_offset, disp_cond, style=4)

        for p_offset, prot in enumerate(ALL_PROTEINS):
            r = sr + 2 + p_offset
            is_ctrl = prot == LOADING_CONTROL
            ws_raw.set_str(r, 1, prot, style=7 if is_ctrl else 5)
            for c_offset, raw_cond in enumerate(RAW_CONDITIONS):
                ws_raw.set_num(
                    r, 2 + c_offset, raw[rep_name][prot][raw_cond], style=9 if is_ctrl else 8
                )

    # --------------------------------------------------------------------------
    # Sheet 2: Normalization (100% live Excel formulas)
    # --------------------------------------------------------------------------
    ws_norm = SheetBuilder("Normalization")
    ws_norm.freeze_cell = "B6"
    ws_norm.col_widths = {
        1: 16, 2: 14, 3: 14, 4: 14, 5: 14, 6: 14,
        7: 4,
        8: 16, 9: 14, 10: 14, 11: 14, 12: 14, 13: 14,
    }
    ws_norm.row_heights[1] = 24
    ws_norm.row_heights[2] = 24

    ws_norm.set_str(1, 1, "Two-Step Western Blot Densitometry Normalization (Formula-Driven)", style=1)
    ws_norm.merge("A1:M1")
    ws_norm.set_str(
        2,
        1,
        "Step 1 (Columns A–F): Target intensity / β-actin intensity within each lane. "
        "Step 2 (Columns H–M): Step 1 ratio normalized to shCtrl (= 1.000) within each biological replicate.",
        style=2,
    )
    ws_norm.merge("A2:M2")

    norm_rep_data_start = {}
    for rep_idx, rep_name in enumerate(REPLICATE_SHEETS):
        sr = 4 + rep_idx * 8  # 4, 12, 20
        norm_rep_data_start[rep_name] = sr + 2  # 6, 14, 22
        raw_sr = raw_rep_start_rows[rep_name]
        raw_actin_row = raw_sr + 2 + len(TARGET_PROTEINS)  # 11, 20, 29

        ws_norm.row_heights[sr] = 20
        ws_norm.row_heights[sr + 1] = 20

        # Step 1 Banner & Headers (A:F)
        ws_norm.set_str(sr, 1, f"Step 1 — Replicate {rep_idx + 1}: Target / β-actin", style=3)
        ws_norm.merge(f"A{sr}:F{sr}")
        ws_norm.set_str(sr + 1, 1, "Protein", style=4)
        for c_offset, disp_cond in enumerate(DISPLAY_CONDITIONS):
            ws_norm.set_str(sr + 1, 2 + c_offset, disp_cond, style=4)

        # Step 2 Banner & Headers (H:M)
        ws_norm.set_str(
            sr, 8, f"Step 2 — Replicate {rep_idx + 1}: Relative Expression (Fold Change vs. shCtrl)", style=20
        )
        ws_norm.merge(f"H{sr}:M{sr}")
        ws_norm.set_str(sr + 1, 8, "Protein", style=4)
        for c_offset, disp_cond in enumerate(DISPLAY_CONDITIONS):
            ws_norm.set_str(sr + 1, 9 + c_offset, disp_cond, style=4)

        for p_offset, prot in enumerate(TARGET_PROTEINS):
            r = sr + 2 + p_offset
            raw_r = raw_sr + 2 + p_offset

            ws_norm.set_str(r, 1, prot, style=5)
            ws_norm.set_str(r, 8, prot, style=5)

            for c_offset, raw_cond in enumerate(RAW_CONDITIONS):
                raw_col_let = index_to_col_letters(2 + c_offset)  # B..F
                f_step1 = f"Raw_Data!{raw_col_let}{raw_r}/Raw_Data!{raw_col_let}${raw_actin_row}"
                ws_norm.set_formula_num(r, 2 + c_offset, f_step1, step1[rep_name][prot][raw_cond], style=10)

                f_step2 = f"{raw_col_let}{r}/$B{r}"
                ws_norm.set_formula_num(
                    r,
                    9 + c_offset,
                    f_step2,
                    step2[rep_name][prot][raw_cond],
                    style=11 if raw_cond == "shCtrl" else 10,
                )

    # --------------------------------------------------------------------------
    # Sheet 3: Summary_and_Stats (100% live Excel formulas)
    # --------------------------------------------------------------------------
    ws_stat = SheetBuilder("Summary_and_Stats")
    ws_stat.freeze_cell = "B6"
    ws_stat.col_widths = {
        1: 34, 2: 14, 3: 15, 4: 15, 5: 15, 6: 15,
        7: 4,
        8: 14, 9: 15, 10: 11, 11: 11, 12: 11, 13: 15, 14: 11, 15: 11, 16: 12, 17: 15, 18: 13,
    }
    ws_stat.row_heights[1] = 24
    ws_stat.row_heights[2] = 28

    ws_stat.set_str(
        1, 1, "SW-480 Western Blot Quantification Summary and Statistical Analysis (n = 3)", style=1
    )
    ws_stat.merge("A1:R1")
    ws_stat.set_str(
        2,
        1,
        "All fold-change, error (SD, SEM), and p-value cells use live Excel formulas. "
        "Statistical test: two-tailed paired t-test on per-replicate normalized values vs. shCtrl (= 1.0), "
        "mathematically identical to a two-tailed one-sample t-test against μ = 1.0 (df = 2).",
        style=2,
    )
    ws_stat.merge("A2:R2")

    # Track per-protein row coordinates for linking charts & consolidated table
    protein_block_rows: dict[str, dict[str, int]] = {}

    for p_idx, prot in enumerate(TARGET_PROTEINS):
        sr = 4 + p_idx * 14  # 4, 18, 32, 46, 60
        ws_stat.row_heights[sr] = 20
        ws_stat.row_heights[sr + 1] = 20

        ws_stat.set_str(
            sr, 1, f"{prot} — Relative Protein Level (Normalized to β-actin and shCtrl)", style=3
        )
        ws_stat.merge(f"A{sr}:F{sr}")

        ws_stat.set_str(sr + 1, 1, "Metric", style=4)
        for c_offset, disp_cond in enumerate(DISPLAY_CONDITIONS):
            ws_stat.set_str(sr + 1, 2 + c_offset, disp_cond, style=4)

        r_rep1 = sr + 2
        r_rep2 = sr + 3
        r_rep3 = sr + 4
        r_mean = sr + 5
        r_sd = sr + 6
        r_sem = sr + 7
        r_sd_low = sr + 8
        r_tstat = sr + 9
        r_pval = sr + 10
        r_sig = sr + 11

        protein_block_rows[prot] = {
            "header": sr + 1,
            "rep1": r_rep1,
            "rep2": r_rep2,
            "rep3": r_rep3,
            "mean": r_mean,
            "sd": r_sd,
            "sem": r_sem,
            "sd_low": r_sd_low,
            "tstat": r_tstat,
            "pval": r_pval,
            "sig": r_sig,
        }

        ws_stat.set_str(r_rep1, 1, "Replicate 1 (Normalized FC)", style=5)
        ws_stat.set_str(r_rep2, 1, "Replicate 2 (Normalized FC)", style=5)
        ws_stat.set_str(r_rep3, 1, "Replicate 3 (Normalized FC)", style=5)
        ws_stat.set_str(r_mean, 1, "Mean (Fold Change vs. shCtrl)", style=6)
        ws_stat.set_str(r_sd, 1, "SD (Standard Deviation)", style=5)
        ws_stat.set_str(r_sem, 1, "SEM (Standard Error of Mean)", style=5)
        ws_stat.set_str(r_sd_low, 1, "Chart Lower Error (min(Mean, SD))", style=5)
        ws_stat.set_str(r_tstat, 1, "t-statistic (vs. shCtrl = 1.0)", style=5)
        ws_stat.set_str(r_pval, 1, "p-value (vs. shCtrl, two-tailed)", style=6)
        ws_stat.set_str(r_sig, 1, "Significance (vs. shCtrl)", style=5)

        for c_offset, raw_cond in enumerate(RAW_CONDITIONS):
            col = 2 + c_offset
            col_let = index_to_col_letters(col)
            norm_col_let = index_to_col_letters(9 + c_offset)  # I..M in Normalization

            # Link Replicate 1, 2, 3 from Normalization Step 2
            for rep_i, (rep_name, r_target) in enumerate(
                zip(REPLICATE_SHEETS, [r_rep1, r_rep2, r_rep3])
            ):
                norm_r = norm_rep_data_start[rep_name] + p_idx
                ws_stat.set_formula_num(
                    r_target,
                    col,
                    f"Normalization!{norm_col_let}{norm_r}",
                    step2[rep_name][prot][raw_cond],
                    style=10,
                )

            st = stats[prot][raw_cond]
            rep_rng = f"{col_let}{r_rep1}:{col_let}{r_rep3}"
            ctrl_rng = f"$B${r_rep1}:$B${r_rep3}"

            ws_stat.set_formula_num(r_mean, col, f"AVERAGE({rep_rng})", st["mean"], style=11)
            ws_stat.set_formula_num(r_sd, col, f"STDEV({rep_rng})", st["sd"], style=12)
            ws_stat.set_formula_num(
                r_sem, col, f"{col_let}{r_sd}/SQRT(COUNT({rep_rng}))", st["sem"], style=12
            )
            ws_stat.set_formula_num(
                r_sd_low,
                col,
                f"MIN({col_let}{r_mean},{col_let}{r_sd})",
                st["sd_lower_capped"],
                style=12,
            )

            if raw_cond == "shCtrl":
                ws_stat.set_str(r_tstat, col, "Ref", style=19)
                ws_stat.set_str(r_pval, col, "Ref", style=19)
                ws_stat.set_str(r_sig, col, "Ref", style=19)
            else:
                ws_stat.set_formula_num(
                    r_tstat,
                    col,
                    f"({col_let}{r_mean}-1)/{col_let}{r_sem}",
                    st["t_stat"],
                    style=13,
                )
                ws_stat.set_formula_num(
                    r_pval,
                    col,
                    f"TTEST({rep_rng},{ctrl_rng},2,1)",
                    st["p_val"],
                    style=14,
                )
                ws_stat.set_formula_str(
                    r_sig,
                    col,
                    f'IF({col_let}{r_pval}<0.001,"***",IF({col_let}{r_pval}<0.01,"**",IF({col_let}{r_pval}<0.05,"*","ns")))',
                    st["sig"],
                    style=16 if st["sig"] != "ns" else 15,
                )

    # Consolidated Master Summary Table (Columns H:R, rows 4..30)
    ws_stat.set_str(
        4, 8, "Consolidated Statistical Summary Table (All Target Proteins vs. shCtrl)", style=20
    )
    ws_stat.merge("H4:R4")
    master_headers = [
        "Protein",
        "Condition",
        "Rep 1",
        "Rep 2",
        "Rep 3",
        "Mean Fold Change",
        "SD",
        "SEM",
        "t-statistic",
        "p-value (vs. shCtrl)",
        "Significance",
    ]
    ws_stat.row_heights[5] = 26
    for h_idx, h_text in enumerate(master_headers):
        ws_stat.set_str(5, 8 + h_idx, h_text, style=21)

    m_row = 6
    for prot in TARGET_PROTEINS:
        br = protein_block_rows[prot]
        for c_offset, (raw_cond, disp_cond) in enumerate(CONDITION_MAP):
            col_let = index_to_col_letters(2 + c_offset)
            st = stats[prot][raw_cond]
            ws_stat.set_str(m_row, 8, prot, style=22)
            ws_stat.set_str(m_row, 9, disp_cond, style=5)
            ws_stat.set_formula_num(m_row, 10, f"{col_let}{br['rep1']}", st["reps"][0], style=10)
            ws_stat.set_formula_num(m_row, 11, f"{col_let}{br['rep2']}", st["reps"][1], style=10)
            ws_stat.set_formula_num(m_row, 12, f"{col_let}{br['rep3']}", st["reps"][2], style=10)
            ws_stat.set_formula_num(m_row, 13, f"{col_let}{br['mean']}", st["mean"], style=11)
            ws_stat.set_formula_num(m_row, 14, f"{col_let}{br['sd']}", st["sd"], style=12)
            ws_stat.set_formula_num(m_row, 15, f"{col_let}{br['sem']}", st["sem"], style=12)
            if raw_cond == "shCtrl":
                ws_stat.set_str(m_row, 16, "Ref", style=19)
                ws_stat.set_str(m_row, 17, "Ref", style=19)
                ws_stat.set_str(m_row, 18, "Ref", style=19)
            else:
                ws_stat.set_formula_num(m_row, 16, f"{col_let}{br['tstat']}", st["t_stat"], style=13)
                ws_stat.set_formula_num(m_row, 17, f"{col_let}{br['pval']}", st["p_val"], style=14)
                ws_stat.set_formula_str(
                    m_row,
                    18,
                    f"{col_let}{br['sig']}",
                    st["sig"],
                    style=16 if st["sig"] != "ns" else 15,
                )
            m_row += 1

    # Methodology & Excel Formulas Note Box (H32:R39) — concise lines matching uniform row height
    ws_stat.set_str(32, 8, "Normalization and Statistical Methodology Notes", style=17)
    ws_stat.merge("H32:R32")
    notes = [
        "1. Step 1 (Loading Control): Target band intensity / β-actin band intensity within each lane for each biological replicate (n = 3).",
        "2. Step 2 (Fold Change): Within each replicate, Target/β-actin is divided by shCtrl Target/β-actin so shCtrl = 1.000 per replicate.",
        "3. Summary Metrics: Mean = AVERAGE(Rep1:Rep3); SD = STDEV(Rep1:Rep3) (sample SD, n − 1); SEM = SD / SQRT(COUNT(Rep1:Rep3)).",
        "4. Hypothesis Test: Two-tailed paired t-test vs. shCtrl (= 1.000) via TTEST(sample, shCtrl, 2, 1), identical to a two-tailed one-sample t-test (μ = 1.0, df = 2).",
        "5. Significance Thresholds: * p < 0.05; ** p < 0.01; *** p < 0.001; ns, not significant (p ≥ 0.05); Ref, shCtrl baseline reference.",
        "6. Chart Error Bars: Upper error bars show +SD; lower error bars show min(Mean, SD) to avoid extending below zero relative abundance.",
    ]
    for n_idx, note_text in enumerate(notes):
        nr = 33 + n_idx
        ws_stat.set_str(nr, 8, note_text, style=18)
        ws_stat.merge(f"H{nr}:R{nr}")

    # --------------------------------------------------------------------------
    # Sheet 4: Barplots (5 Native Excel Charts + Reference Summary Card)
    # --------------------------------------------------------------------------
    ws_plot = SheetBuilder("Barplots")
    ws_plot.show_gridlines = False
    ws_plot.drawing_rid = "rId1"
    for c_i in range(1, 18):
        ws_plot.col_widths[c_i] = 10.5
    ws_plot.col_widths[9] = 3.0  # spacer column I
    ws_plot.col_widths[10] = 12.0
    ws_plot.col_widths[11] = 13.5
    ws_plot.col_widths[12] = 11.5
    ws_plot.col_widths[13] = 10.0
    ws_plot.col_widths[14] = 10.0
    ws_plot.col_widths[15] = 11.5
    ws_plot.col_widths[16] = 9.0

    ws_plot.row_heights[1] = 24
    ws_plot.row_heights[2] = 28
    ws_plot.set_str(
        1, 1, "SW-480 Western Blot Quantification Barplots (Separate Chart per Gene, Mean ± SD, n = 3)", style=1
    )
    ws_plot.merge("A1:P1")
    ws_plot.set_str(
        2,
        1,
        "Native Excel barplots linked dynamically to Summary_and_Stats. Error bars represent SD across 3 independent biological replicates. "
        "Significance vs. shCtrl (two-tailed one-sample / paired t-test): * p < 0.05, ** p < 0.01, *** p < 0.001.",
        style=2,
    )
    ws_plot.merge("A2:P2")

    # Compact formula-linked Knockdown Statistics Card beside Chart 5 (J42:P63)
    card_sr = 42
    ws_plot.row_heights[card_sr] = 20
    ws_plot.row_heights[card_sr + 1] = 22
    ws_plot.set_str(card_sr, 10, "Knockdown Fold Change & p-value Summary (vs. shCtrl = 1.000)", style=20)
    ws_plot.merge(f"J{card_sr}:P{card_sr}")
    card_headers = ["Protein", "Condition", "Mean FC", "SD", "SEM", "p-value", "Sig."]
    for ch_i, ch_txt in enumerate(card_headers):
        ws_plot.set_str(card_sr + 1, 10 + ch_i, ch_txt, style=21)

    cr = card_sr + 2
    for prot in TARGET_PROTEINS:
        br = protein_block_rows[prot]
        for c_offset, (raw_cond, disp_cond) in enumerate(CONDITION_MAP):
            if raw_cond == "shCtrl":
                continue
            col_let = index_to_col_letters(2 + c_offset)
            st = stats[prot][raw_cond]
            ws_plot.set_str(cr, 10, prot, style=22)
            ws_plot.set_str(cr, 11, disp_cond, style=5)
            ws_plot.set_formula_num(cr, 12, f"Summary_and_Stats!{col_let}{br['mean']}", st["mean"], style=11)
            ws_plot.set_formula_num(cr, 13, f"Summary_and_Stats!{col_let}{br['sd']}", st["sd"], style=12)
            ws_plot.set_formula_num(cr, 14, f"Summary_and_Stats!{col_let}{br['sem']}", st["sem"], style=12)
            ws_plot.set_formula_num(cr, 15, f"Summary_and_Stats!{col_let}{br['pval']}", st["p_val"], style=14)
            ws_plot.set_formula_str(
                cr,
                16,
                f"Summary_and_Stats!{col_let}{br['sig']}",
                st["sig"],
                style=16 if st["sig"] != "ns" else 15,
            )
            cr += 1

    # Build the 5 native Excel bar chart XML files
    chart_xmls: list[tuple[str, str]] = []
    # 0-based (col1, row1, col2, row2) anchors for neat uniform 2-column grid (all 18 rows tall)
    chart_anchors = [
        ("rId1", 0, 3, 8, 21),   # COPS7A     -> A4:H21
        ("rId2", 9, 3, 16, 21),  # COPS7B     -> J4:P21
        ("rId3", 0, 22, 8, 40),  # E-cadherin -> A23:H40
        ("rId4", 9, 22, 16, 40), # Snail      -> J23:P40
        ("rId5", 0, 41, 8, 59),  # Vimentin   -> A42:H59
    ]

    for idx, prot in enumerate(TARGET_PROTEINS, start=1):
        br = protein_block_rows[prot]
        cat_f = f"Summary_and_Stats!$B${br['header']}:$F${br['header']}"
        val_f = f"Summary_and_Stats!$B${br['mean']}:$F${br['mean']}"
        err_p_f = f"Summary_and_Stats!$B${br['sd']}:$F${br['sd']}"
        err_m_f = f"Summary_and_Stats!$B${br['sd_low']}:$F${br['sd_low']}"

        means = [stats[prot][c]["mean"] for c in RAW_CONDITIONS]
        sds = [stats[prot][c]["sd"] for c in RAW_CONDITIONS]
        sds_low = [stats[prot][c]["sd_lower_capped"] for c in RAW_CONDITIONS]

        c_xml = build_bar_chart_xml(
            protein=prot,
            cat_formula=cat_f,
            val_formula=val_f,
            err_plus_formula=err_p_f,
            err_minus_formula=err_m_f,
            categories=DISPLAY_CONDITIONS,
            means=means,
            sds=sds,
            sds_lower=sds_low,
        )
        chart_xmls.append((f"xl/charts/chart{idx}.xml", c_xml))

    drawing_xml = build_drawing_xml(chart_anchors)

    # --------------------------------------------------------------------------
    # Package OOXML ZIP Archive
    # --------------------------------------------------------------------------
    content_types_xml = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">
  <Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>
  <Default Extension="xml" ContentType="application/xml"/>
  <Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>
  <Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>
  <Override PartName="/xl/worksheets/sheet1.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>
  <Override PartName="/xl/worksheets/sheet2.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>
  <Override PartName="/xl/worksheets/sheet3.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>
  <Override PartName="/xl/worksheets/sheet4.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>
  <Override PartName="/xl/drawings/drawing1.xml" ContentType="application/vnd.openxmlformats-officedocument.drawing+xml"/>
  <Override PartName="/xl/charts/chart1.xml" ContentType="application/vnd.openxmlformats-officedocument.drawingml.chart+xml"/>
  <Override PartName="/xl/charts/chart2.xml" ContentType="application/vnd.openxmlformats-officedocument.drawingml.chart+xml"/>
  <Override PartName="/xl/charts/chart3.xml" ContentType="application/vnd.openxmlformats-officedocument.drawingml.chart+xml"/>
  <Override PartName="/xl/charts/chart4.xml" ContentType="application/vnd.openxmlformats-officedocument.drawingml.chart+xml"/>
  <Override PartName="/xl/charts/chart5.xml" ContentType="application/vnd.openxmlformats-officedocument.drawingml.chart+xml"/>
</Types>
"""

    root_rels_xml = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/>
</Relationships>
"""

    workbook_xml = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"
          xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships">
  <bookViews>
    <workbookView activeTab="3"/>
  </bookViews>
  <sheets>
    <sheet name="Raw_Data" sheetId="1" r:id="rId1"/>
    <sheet name="Normalization" sheetId="2" r:id="rId2"/>
    <sheet name="Summary_and_Stats" sheetId="3" r:id="rId3"/>
    <sheet name="Barplots" sheetId="4" r:id="rId4"/>
  </sheets>
  <calcPr calcId="191029" fullCalcOnLoad="1"/>
</workbook>
"""

    workbook_rels_xml = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet1.xml"/>
  <Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet2.xml"/>
  <Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet3.xml"/>
  <Relationship Id="rId4" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet4.xml"/>
  <Relationship Id="rId5" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/styles" Target="styles.xml"/>
</Relationships>
"""

    sheet4_rels_xml = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/drawing" Target="../drawings/drawing1.xml"/>
</Relationships>
"""

    drawing_rels_xml = """<?xml version="1.0" encoding="UTF-8" standalone="yes"?>
<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">
  <Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/chart" Target="../charts/chart1.xml"/>
  <Relationship Id="rId2" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/chart" Target="../charts/chart2.xml"/>
  <Relationship Id="rId3" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/chart" Target="../charts/chart3.xml"/>
  <Relationship Id="rId4" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/chart" Target="../charts/chart4.xml"/>
  <Relationship Id="rId5" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/chart" Target="../charts/chart5.xml"/>
</Relationships>
"""

    with zipfile.ZipFile(OUTPUT_XLSX, "w", compression=zipfile.ZIP_DEFLATED) as zout:
        zout.writestr("[Content_Types].xml", content_types_xml)
        zout.writestr("_rels/.rels", root_rels_xml)
        zout.writestr("xl/workbook.xml", workbook_xml)
        zout.writestr("xl/_rels/workbook.xml.rels", workbook_rels_xml)
        zout.writestr("xl/styles.xml", build_styles_xml())
        zout.writestr("xl/worksheets/sheet1.xml", ws_raw.to_xml())
        zout.writestr("xl/worksheets/sheet2.xml", ws_norm.to_xml())
        zout.writestr("xl/worksheets/sheet3.xml", ws_stat.to_xml())
        zout.writestr("xl/worksheets/sheet4.xml", ws_plot.to_xml())
        zout.writestr("xl/worksheets/_rels/sheet4.xml.rels", sheet4_rels_xml)
        zout.writestr("xl/drawings/drawing1.xml", drawing_xml)
        zout.writestr("xl/drawings/_rels/drawing1.xml.rels", drawing_rels_xml)
        for path, xml_str in chart_xmls:
            zout.writestr(path, xml_str)

    print(f"Successfully generated: {OUTPUT_XLSX}")


if __name__ == "__main__":
    generate_workbook()
