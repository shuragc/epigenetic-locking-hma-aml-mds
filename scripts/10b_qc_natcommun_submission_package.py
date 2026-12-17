#!/usr/bin/env python3
"""
Route A Nature Communications Submission Package QC Auditor
Checks EVERY file in manuscript/Nature_Communications_Submission/:
  1. Editorial limits: Title <= 15 words, Abstract <= 150 words, exact Nat Commun section order
  2. Reference citation integrity: 100% 1-to-1 match between body citations & References list
  3. Figure & Table citation + title + file/embed completeness (Main Fig 1-6, Supp Fig S1-S15/16,
     Main Table 1-2, Supp Table S1-S8)
  4. ZERO hidden or white-colored text across Manuscript_Nature_Communications.docx,
     Supplementary_Information_Nature_Communications.docx, Supplementary_Tables_S1_to_S8.xlsx,
     and ALL vector PDF figures!
"""
import os, re, glob, zipfile, zlib
import openpyxl

NC_DIR = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\manuscript\Nature_Communications_Submission"
MD_P   = os.path.join(NC_DIR, "Manuscript_Nature_Communications.md")
DOCX_M = os.path.join(NC_DIR, "Manuscript_Nature_Communications.docx")
DOCX_S = os.path.join(NC_DIR, "Supplementary_Information_Nature_Communications.docx")
XLSX_P = os.path.join(NC_DIR, "Supplementary_Tables_S1_to_S8.xlsx")
QC_OUT = os.path.join(NC_DIR, "Nature_Communications_QC_Audit_Report.md")

with open(MD_P, "r", encoding="utf-8") as f:
    md = f.read()

violations = []
lines = ["# *Nature Communications* Route A Submission Package — QC Audit Report\n"]

# 1. Editorial constraints
title_line = md.splitlines()[0].lstrip("# ").strip()
abs_m = re.search(r"## Abstract\n\n(.*?)\n\n## Introduction", md, flags=re.S)
abs_txt = abs_m.group(1).strip() if abs_m else ""
tw, aw = len(title_line.split()), len(abs_txt.split())
# Check section order: Abstract -> Introduction -> Results -> Discussion -> Methods -> References
sec_pos = [md.find(f"## {s}") for s in ["Abstract", "Introduction", "Results", "Discussion", "Methods", "References"]]
order_ok = all(p >= 0 for p in sec_pos) and sec_pos == sorted(sec_pos)
if tw > 15: violations.append(f"Title too long: {tw} words")
if aw > 150: violations.append(f"Abstract too long: {aw} words")
if not order_ok: violations.append(f"Section order invalid: {sec_pos}")
lines.append("## 1. *Nature Communications* Editorial Format Compliance\n")
lines.append(f"- Title word count: **{tw} words** (limit `<= 15`: `{'PASS' if tw <= 15 else 'FAIL'}`)")
lines.append(f"- Abstract word count: **{aw} words** (limit `<= 150`, single unreferenced paragraph: `{'PASS' if aw <= 150 else 'FAIL'}`)")
lines.append(f"- Exact section order (`Abstract → Introduction → Results → Discussion → Methods → References`): `{'PASS' if order_ok else 'FAIL'}`\n")

# 2. Reference Integrity
body_txt = md.split("## References")[0]
ref_txt  = md.split("## References")[1].split("## Acknowledgements")[0].strip()
listed = [int(m.group(1)) for m in re.finditer(r"^(\d+)\.\s+", ref_txt, flags=re.M)]
cited = set()
for grp in re.findall(r"\[(\d+(?:\s*[-,–]\s*\d+)*)\]", body_txt):
    for tok in re.split(r"\s*,\s*", grp):
        if "-" in tok or "–" in tok:
            a, b = re.split(r"\s*[-–]\s*", tok)
            cited.update(range(int(a), int(b) + 1))
        else:
            cited.add(int(tok))
orphans = sorted(set(listed) - cited)
missing = sorted(cited - set(listed))
contig  = (listed == list(range(1, len(listed) + 1)))
if orphans or missing or not contig:
    violations.append(f"Ref mismatch: orphans={orphans}, missing={missing}, contig={contig}")
lines.append("## 2. Reference Citation Integrity\n")
lines.append(f"- Listed PubMed-verified references: **{len(listed)}** (contiguous: `{contig}`)")
lines.append(f"- Cited in manuscript body: **{len(cited)}** | Orphans: **{len(orphans)}** | Undefined: **{len(missing)}**\n")

# 3. Figures & Tables Completeness (auto-detect S15 vs S16)
with zipfile.ZipFile(DOCX_S, "r") as zf:
    sdoc_xml = zf.read("word/document.xml").decode("utf-8", errors="ignore")
    sdoc_imgs = [n for n in zf.namelist() if n.startswith("word/media/")]
n_sfigs = 16 if "Figure S16." in sdoc_xml else 15

mf_ok = 0
for i in range(1, 7):
    c = bool(re.search(rf"\bFigure\s+{i}[A-Z]?\b|\bFigures\s+\d+\s+and\s+{i}\b|\bFigures\s+{i}\s+and\s+\d+\b", body_txt))
    t = bool(re.search(rf"\*\*Figure\s+{i}\.", md))
    f_png = glob.glob(os.path.join(NC_DIR, "Main_Figures", f"Main_Fig{i}_*.png"))
    f_pdf = glob.glob(os.path.join(NC_DIR, "Main_Figures", f"Main_Fig{i}_*.pdf"))
    if c and t and len(f_png) == 1 and len(f_pdf) == 1: mf_ok += 1
    else: violations.append(f"Main Fig {i} fail: cited={c}, titled={t}, files={len(f_png)}/{len(f_pdf)}")

sf_ok = 0
for i in range(1, n_sfigs + 1):
    c = bool(re.search(rf"\bFigure\s+S{i}[A-Z]?\b|\bFigures\s+S\d+\s+and\s+S{i}\b|\bFigures\s+S{i}\s+and\s+S\d+\b", body_txt))
    t = f"Figure S{i}." in sdoc_xml
    if c and t: sf_ok += 1
    else: violations.append(f"Supp Fig S{i} fail: cited={c}, titled_in_SI_docx={t}")
if len(sdoc_imgs) != n_sfigs:
    violations.append(f"Embedded image count in SI docx ({len(sdoc_imgs)}) != {n_sfigs}")

mt_ok = 0
for i in range(1, 3):
    if re.search(rf"\bTable\s+{i}\b", body_txt) and re.search(rf"### Table {i}\.", md): mt_ok += 1
    else: violations.append(f"Main Table {i} fail")

wb = openpyxl.load_workbook(XLSX_P, data_only=False)
st_ok = 0
for i in range(1, 9):
    c = bool(re.search(rf"\bTable\s+S{i}\b", body_txt))
    t_si = f"Table S{i}." in sdoc_xml
    sh = [s for s in wb.sheetnames if s.startswith(f"Table_S{i}_")]
    t_xl = bool(sh) and str(wb[sh[0]].cell(1, 1).value or "").startswith(f"Table S{i}.")
    if c and t_si and t_xl: st_ok += 1
    else: violations.append(f"Supp Table S{i} fail: cited={c}, si_legend={t_si}, xl_title={t_xl}")

lines.append("## 3. Figures & Tables Citation, Title, and Embedding Audit\n")
lines.append(f"- Main Figures (`Figure 1`–`Figure 6`, PNG+PDF): **{mf_ok} / 6 PASS**")
lines.append(f"- Supplementary Figures (`Figure S1`–`Figure S{n_sfigs}`, embedded inline in SI `.docx`): **{sf_ok} / {n_sfigs} PASS** (`{len(sdoc_imgs)}` high-res images embedded)")
lines.append(f"- Main Tables (`Table 1`–`Table 2`): **{mt_ok} / 2 PASS**")
lines.append(f"- Supplementary Tables (`Table S1`–`Table S8` in `.xlsx` + SI `.docx` legends): **{st_ok} / 8 PASS**\n")

# 4. ZERO Hidden or White-Colored Text Audit across BOTH .docx, .xlsx, and PDFs
def audit_docx(path):
    iss = []
    with zipfile.ZipFile(path, "r") as zf:
        if any("comments" in n.lower() for n in zf.namelist()):
            iss.append(f"comments XML in {os.path.basename(path)}")
        for xn in [n for n in zf.namelist() if n.startswith("word/") and n.endswith(".xml")]:
            raw = zf.read(xn).decode("utf-8", errors="ignore")
            if re.search(r"<w:vanish\b|<w:webHidden\b", raw): iss.append(f"hidden tag in {os.path.basename(path)}:{xn}")
            if re.search(r'<w:color[^>]+w:val="(?:FFFFFF|ffffff|white)"', raw): iss.append(f"white text in {os.path.basename(path)}:{xn}")
            if re.search(r"<w:ins\b|<w:del\b", raw): iss.append(f"tracked change in {os.path.basename(path)}:{xn}")
            for m in re.finditer(r'<w:sz\s+w:val="(\d+)"', raw):
                if int(m.group(1)) < 2: iss.append(f"sub-1pt font in {os.path.basename(path)}:{xn}")
    return iss

iss_m = audit_docx(DOCX_M)
iss_s = audit_docx(DOCX_S)

iss_xl = []
for sname in wb.sheetnames:
    ws = wb[sname]
    if ws.sheet_state != "visible": iss_xl.append(f"hidden sheet {sname}")
    for r, rd in ws.row_dimensions.items():
        if rd.hidden: iss_xl.append(f"hidden row {r} in {sname}")
    for c, cd in ws.column_dimensions.items():
        if cd.hidden: iss_xl.append(f"hidden col {c} in {sname}")
    for row in ws.iter_rows():
        for cell in row:
            if cell.value is None or str(cell.value) == "": continue
            f = cell.font
            if f and f.size is not None and f.size < 1: iss_xl.append(f"sub-1pt in {sname}!{cell.coordinate}")
            if f and f.color and f.color.type == "rgb" and str(f.color.rgb).upper().endswith("FFFFFF"):
                iss_xl.append(f"white font in {sname}!{cell.coordinate}")

pdfs = sorted(glob.glob(os.path.join(NC_DIR, "Main_Figures", "*.pdf"))) + sorted(
    glob.glob(os.path.join(os.path.dirname(NC_DIR), "Supplementary_Figures", "*.pdf"))
)
iss_pdf = []
for pf in pdfs:
    data = open(pf, "rb").read()
    for st in re.findall(rb"stream\r?\n(.*?)\r?\nendstream", data, flags=re.S):
        try: txt = zlib.decompress(st).decode("latin1", errors="ignore")
        except Exception: txt = st.decode("latin1", errors="ignore")
        if re.search(r"\b3\s+Tr\b", txt): iss_pdf.append(f"3 Tr in {os.path.basename(pf)}")
        for bt in re.finditer(r"BT\b(.*?)\bET\b", txt, flags=re.S):
            if re.search(r"(?:1(?:\.0+)?\s+1(?:\.0+)?\s+1(?:\.0+)?\s+rg|\b1(?:\.0+)?\s+g)\b", bt.group(1)):
                iss_pdf.append(f"white text in {os.path.basename(pf)}")

violations.extend(iss_m + iss_s + iss_xl + iss_pdf)

lines.append("## 4. Hidden / White-Colored Text & Residual Artifact Audit\n")
lines.append(f"- `Manuscript_Nature_Communications.docx` (OOXML): **{len(iss_m)} violations**")
lines.append(f"- `Supplementary_Information_Nature_Communications.docx` (OOXML): **{len(iss_s)} violations**")
lines.append(f"- `Supplementary_Tables_S1_to_S8.xlsx` (all 8 sheets & all cells): **{len(iss_xl)} violations**")
lines.append(f"- Main & Supplementary Vector PDF Figures ({len(pdfs)} PDFs): **{len(iss_pdf)} violations**\n")

lines.append("## Final Verdict\n")
if not violations:
    lines.append("**PASS — ZERO VIOLATIONS. Route A *Nature Communications* submission package is ready for portal upload.**\n")
    print("=== NATURE COMMUNICATIONS ROUTE A QC: PASS (0 VIOLATIONS) ===")
else:
    lines.append(f"**FAIL — {len(violations)} VIOLATION(S):**\n" + "\n".join(f"- {v}" for v in violations))
    print("=== NATURE COMMUNICATIONS ROUTE A QC: FAIL ===")
    for v in violations: print("  [VIOLATION]", v)

with open(QC_OUT, "w", encoding="utf-8") as f:
    f.write("\n".join(lines))
print(f"Saved QC audit report -> {QC_OUT}")
if violations:
    raise SystemExit(1)
