#!/usr/bin/env python3
"""
MANDATORY SUBMISSION PACKAGE QC AUDITOR (per submission-package-qc.md policy)
Performs exhaustive automated verification across ALL files in manuscript/:
  1. Reference Citation Integrity (100% 1-to-1 match between body citations & References list)
  2. Figure & Table Citation + Title Completeness (Main Fig 1-6, Supp Fig S1-S15,
     Main Table 1-2, Supp Table S1-S8 in .xlsx)
  3. Zero Hidden or White-Colored Text across .docx (raw OOXML), .xlsx (every cell/row/col/sheet),
     and .pdf figures (decompressed PDF streams checking 3 Tr and white text fills)!
"""
import os, re, glob, zipfile, zlib
import xml.etree.ElementTree as ET
import openpyxl

MS_DIR   = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\manuscript"
MD_PATH  = os.path.join(MS_DIR, "Manuscript_HMA_Methylation_Transcriptome_AML_MDS.md")
DOCX_PATH = os.path.join(MS_DIR, "Manuscript_HMA_Methylation_Transcriptome_AML_MDS.docx")
XLSX_PATH = os.path.join(MS_DIR, "Supplementary_Tables_S1_to_S8.xlsx")
QC_REPORT = os.path.join(MS_DIR, "Submission_Package_QC_Report.md")

violations = []
report_lines = ["# Submission Package Quality Control (QC) Audit Report\n"]

with open(MD_PATH, "r", encoding="utf-8") as f:
    md = f.read()

# Split body (up to ## Main Tables) vs References
body_txt = md.split("## Main Tables")[0]
ref_sec  = md.split("## References")[1].strip()

# ==============================================================================
# CHECK 1: Reference Citation Integrity
# ==============================================================================
print("=== [QC 1] Checking Reference Citation Integrity ===")
listed_nums = [int(m.group(1)) for m in re.finditer(r"^(\d+)\.\s+", ref_sec, flags=re.M)]
cited_nums = set()
# Match bracket groups like [1], [4-7], [9, 10], [14, 15, 29], [30-32]
for grp in re.findall(r"\[(\d+(?:\s*[-,–]\s*\d+)*)\]", body_txt):
    for tok in re.split(r"\s*,\s*", grp):
        if "-" in tok or "–" in tok:
            a, b = re.split(r"\s*[-–]\s*", tok)
            cited_nums.update(range(int(a), int(b) + 1))
        else:
            cited_nums.add(int(tok))

listed_set = set(listed_nums)
orphans = sorted(listed_set - cited_nums)
missing = sorted(cited_nums - listed_set)
expected_seq = list(range(1, len(listed_nums) + 1))
seq_ok = (listed_nums == expected_seq)

print(f"  References listed : {len(listed_nums)} (1..{max(listed_nums) if listed_nums else 0}, contiguous={seq_ok})")
print(f"  Cited in body     : {len(cited_nums)}")
print(f"  Orphan (uncited)  : {orphans}")
print(f"  Undefined in body : {missing}")
if orphans or missing or not seq_ok:
    violations.append(f"QC1 Reference mismatch: orphans={orphans}, missing={missing}, contiguous={seq_ok}")

report_lines.append("## 1. Reference Citation Integrity\n")
report_lines.append(f"- Listed references: **{len(listed_nums)}** (`1`–`{max(listed_nums)}`, strictly contiguous: `{seq_ok}`)")
report_lines.append(f"- Cited in manuscript body: **{len(cited_nums)}** (`{min(cited_nums)}`–`{max(cited_nums)}`)")
report_lines.append(f"- Uncited orphan references: **{len(orphans)}** `{orphans}`")
report_lines.append(f"- Undefined in-text citations: **{len(missing)}** `{missing}`\n")

# ==============================================================================
# CHECK 2: Main & Supplementary Figures + Tables Citation & Title Completeness
# ==============================================================================
print("\n=== [QC 2] Checking Main & Supplementary Figures and Tables ===")
def check_cited_item(pattern, text):
    return bool(re.search(pattern, text))

# Expand plural ranges like "Figures 4 and 5", "Figures S13 and S14", "Tables S1–S8"
main_figs_ok = []
for i in range(1, 7):
    cited = (check_cited_item(rf"\bFigure\s+{i}\b|\bFigures\s+{i}\b|\bFigures\s+\d+\s+and\s+{i}\b", body_txt)
             or check_cited_item(rf"\bFigure\s+{i}[A-Z]\b", body_txt))
    titled = bool(re.search(rf"\*\*Figure\s+{i}\.", md))
    pngs = glob.glob(os.path.join(MS_DIR, "Main_Figures", f"Main_Fig{i}_*.png"))
    pdfs = glob.glob(os.path.join(MS_DIR, "Main_Figures", f"Main_Fig{i}_*.pdf"))
    ok = cited and titled and len(pngs) == 1 and len(pdfs) == 1
    main_figs_ok.append((f"Figure {i}", cited, titled, len(pngs), len(pdfs)))
    if not ok:
        violations.append(f"QC2 Main Figure {i} failed: cited={cited}, titled={titled}, png={len(pngs)}, pdf={len(pdfs)}")

supp_figs_ok = []
for i in range(1, 16):
    cited = (check_cited_item(rf"\bFigure\s+S{i}\b|\bFigures\s+S{i}\b|\bFigures\s+S\d+\s+and\s+S{i}\b|\bFigure\s+S{i}[A-Z]\b", body_txt))
    titled = bool(re.search(rf"\*\*Figure\s+S{i}\.", md))
    pngs = glob.glob(os.path.join(MS_DIR, "Supplementary_Figures", f"Supp_Fig{i}_*.png"))
    pdfs = glob.glob(os.path.join(MS_DIR, "Supplementary_Figures", f"Supp_Fig{i}_*.pdf"))
    ok = cited and titled and len(pngs) == 1 and len(pdfs) == 1
    supp_figs_ok.append((f"Figure S{i}", cited, titled, len(pngs), len(pdfs)))
    if not ok:
        violations.append(f"QC2 Supp Figure S{i} failed: cited={cited}, titled={titled}, png={len(pngs)}, pdf={len(pdfs)}")

main_tabs_ok = []
for i in range(1, 3):
    cited = check_cited_item(rf"\bTable\s+{i}\b", body_txt)
    titled = bool(re.search(rf"###\s+Table\s+{i}\.", md))
    ok = cited and titled
    main_tabs_ok.append((f"Table {i}", cited, titled))
    if not ok:
        violations.append(f"QC2 Main Table {i} failed: cited={cited}, titled={titled}")

wb = openpyxl.load_workbook(XLSX_PATH, data_only=False)
supp_tabs_ok = []
for i in range(1, 9):
    cited = check_cited_item(rf"\bTable\s+S{i}\b", body_txt)
    titled_md = bool(re.search(rf"\*\*Table\s+S{i}\.", md))
    # Check sheet exists and Row 1 has explicit title starting with "Table S{i}."
    sh_hits = [s for s in wb.sheetnames if s.startswith(f"Table_S{i}_")]
    titled_xl = False
    if sh_hits:
        v1 = str(wb[sh_hits[0]].cell(1, 1).value or "")
        titled_xl = v1.startswith(f"Table S{i}.")
    ok = cited and titled_md and len(sh_hits) == 1 and titled_xl
    supp_tabs_ok.append((f"Table S{i}", cited, titled_md, titled_xl))
    if not ok:
        violations.append(f"QC2 Supp Table S{i} failed: cited={cited}, titled_md={titled_md}, sheet={sh_hits}, titled_xl={titled_xl}")

print(f"  Main Figures 1-6  : {sum(1 for x in main_figs_ok if x[1] and x[2] and x[3]==1 and x[4]==1)}/6 PASS")
print(f"  Supp Figures S1-15: {sum(1 for x in supp_figs_ok if x[1] and x[2] and x[3]==1 and x[4]==1)}/15 PASS")
print(f"  Main Tables 1-2   : {sum(1 for x in main_tabs_ok if x[1] and x[2])}/2 PASS")
print(f"  Supp Tables S1-S8 : {sum(1 for x in supp_tabs_ok if x[1] and x[2] and x[3])}/8 PASS")

report_lines.append("## 2. Main & Supplementary Figures and Tables Completeness\n")
report_lines.append(f"- Main Figures (`Figure 1`–`Figure 6`, PNG+PDF): **{sum(1 for x in main_figs_ok if x[1] and x[2] and x[3]==1 and x[4]==1)} / 6** cited in body, titled, and verified on disk")
report_lines.append(f"- Supplementary Figures (`Figure S1`–`Figure S15`, PNG+PDF): **{sum(1 for x in supp_figs_ok if x[1] and x[2] and x[3]==1 and x[4]==1)} / 15** cited in body, titled, and verified on disk")
report_lines.append(f"- Main Tables (`Table 1`–`Table 2`): **{sum(1 for x in main_tabs_ok if x[1] and x[2])} / 2** cited in body and titled")
report_lines.append(f"- Supplementary Tables (`Table S1`–`Table S8` in `.xlsx`): **{sum(1 for x in supp_tabs_ok if x[1] and x[2] and x[3])} / 8** cited in body, titled in manuscript legends, and titled in Excel Row 1\n")

# ==============================================================================
# CHECK 3: ZERO Hidden or White-Colored Text (.docx, .xlsx, .pdf)
# ==============================================================================
print("\n=== [QC 3] Auditing ZERO Hidden or White-Colored Text (.docx, .xlsx, .pdf) ===")

# 3A. Word (.docx) OOXML Audit
docx_issues = []
with zipfile.ZipFile(DOCX_PATH, "r") as zf:
    names = zf.namelist()
    if any("comments" in n.lower() for n in names):
        docx_issues.append("Residual comments XML found in docx")
    for xml_name in [n for n in names if n.startswith("word/") and n.endswith(".xml")]:
        raw = zf.read(xml_name).decode("utf-8", errors="ignore")
        if re.search(r"<w:vanish\b|<w:webHidden\b", raw):
            docx_issues.append(f"Hidden text tag (w:vanish/w:webHidden) in {xml_name}")
        if re.search(r'<w:color[^>]+w:val="(?:FFFFFF|ffffff|white)"', raw):
            docx_issues.append(f"White text color (FFFFFF) in {xml_name}")
        if re.search(r"<w:ins\b|<w:del\b", raw):
            docx_issues.append(f"Tracked revision (w:ins/w:del) in {xml_name}")
        # Check font size < 1 pt (w:sz < 2 half-points)
        for m in re.finditer(r'<w:sz\s+w:val="(\d+)"', raw):
            if int(m.group(1)) < 2:
                docx_issues.append(f"Sub-1pt font size (w:sz={m.group(1)}) in {xml_name}")
print(f"  Word (.docx) hidden/white/revision issues: {len(docx_issues)}")
if docx_issues:
    violations.extend(docx_issues)

# 3B. Excel (.xlsx) Audit (every sheet, every cell, hidden rows/cols/sheets)
xlsx_issues = []
for sname in wb.sheetnames:
    ws = wb[sname]
    if ws.sheet_state != "visible":
        xlsx_issues.append(f"Hidden worksheet: {sname} ({ws.sheet_state})")
    for ridx, rdim in ws.row_dimensions.items():
        if rdim.hidden:
            xlsx_issues.append(f"Hidden row {ridx} in {sname}")
    for ckey, cdim in ws.column_dimensions.items():
        if cdim.hidden:
            xlsx_issues.append(f"Hidden col {ckey} in {sname}")
    for row in ws.iter_rows():
        for cell in row:
            if cell.value is None or str(cell.value) == "":
                continue
            f = cell.font
            if f:
                if f.size is not None and f.size < 1:
                    xlsx_issues.append(f"Sub-1pt font in {sname}!{cell.coordinate}")
                if f.color and f.color.type == "rgb" and f.color.rgb:
                    rgb = str(f.color.rgb).upper()
                    if rgb.endswith("FFFFFF"):
                        xlsx_issues.append(f"White font ({rgb}) in {sname}!{cell.coordinate}")
print(f"  Excel (.xlsx) hidden/white issues        : {len(xlsx_issues)}")
if xlsx_issues:
    violations.extend(xlsx_issues)

# 3C. PDF Figures Audit (all 6 Main + 15 Supp PDFs)
pdf_files = sorted(glob.glob(os.path.join(MS_DIR, "Main_Figures", "*.pdf")) +
                   glob.glob(os.path.join(MS_DIR, "Supplementary_Figures", "*.pdf")))
pdf_issues = []
for pf in pdf_files:
    data = open(pf, "rb").read()
    # Decompress FlateDecode streams & scan for '3 Tr' (invisible text) or white text operator
    streams = re.findall(rb"stream\r?\n(.*?)\r?\nendstream", data, flags=re.S)
    for idx_s, st in enumerate(streams):
        try:
            txt = zlib.decompress(st).decode("latin1", errors="ignore")
        except Exception:
            txt = st.decode("latin1", errors="ignore")
        if re.search(r"\b3\s+Tr\b", txt):
            pdf_issues.append(f"Invisible text render mode (3 Tr) in {os.path.basename(pf)}")
        # Check for BT ... ET blocks immediately preceded by white fill (1 1 1 rg or 1 g)
        # Note: R pdf() uses '1 1 1 rg' for white rectangle/box backgrounds (re f), NOT text;
        # specifically check if a BT..ET block sets white fill inside or has white color active during Tj/TJ
        for bt in re.finditer(r"BT\b(.*?)\bET\b", txt, flags=re.S):
            blk = bt.group(1)
            if re.search(r"(?:1(?:\.0+)?\s+1(?:\.0+)?\s+1(?:\.0+)?\s+rg|\b1(?:\.0+)?\s+g)\b", blk):
                pdf_issues.append(f"White text inside BT..ET in {os.path.basename(pf)}")

print(f"  PDF figures audited ({len(pdf_files)} PDFs) issues  : {len(pdf_issues)}")
if pdf_issues:
    violations.extend(pdf_issues)

report_lines.append("## 3. Hidden / White-Colored Text & Residual Artifact Audit\n")
report_lines.append(f"- Word manuscript (`Manuscript_HMA_Methylation_Transcriptome_AML_MDS.docx` OOXML): **{len(docx_issues)} violations** (zero `w:vanish`, zero `w:webHidden`, zero `#FFFFFF` text, zero `<1pt` text, zero comments/tracked changes)")
report_lines.append(f"- Excel workbook (`Supplementary_Tables_S1_to_S8.xlsx`, all 8 sheets & all populated cells): **{len(xlsx_issues)} violations** (zero hidden sheets/rows/columns, zero `#FFFFFF` font, zero `<1pt` font)")
report_lines.append(f"- Vector PDF figures (`{len(pdf_files)}` PDFs: 6 Main + 15 Supplementary): **{len(pdf_issues)} violations** (zero `3 Tr` invisible text render mode, zero white-text `BT..ET` blocks)\n")

report_lines.append("## Overall Verdict\n")
if len(violations) == 0:
    report_lines.append("**PASS — ZERO VIOLATIONS across all 3 mandatory Submission Package QC checks.**\n")
    print("\n=== OVERALL SUBMISSION PACKAGE QC: PASS (0 VIOLATIONS) ===")
else:
    report_lines.append(f"**FAIL — {len(violations)} VIOLATION(S) FOUND:**\n")
    for v in violations:
        report_lines.append(f"- {v}")
    print("\n=== OVERALL SUBMISSION PACKAGE QC: FAIL ===")
    for v in violations:
        print("  [VIOLATION]", v)

with open(QC_REPORT, "w", encoding="utf-8") as f:
    f.write("\n".join(report_lines))
print(f"Saved QC report -> {QC_REPORT}")
if violations:
    raise SystemExit(1)
