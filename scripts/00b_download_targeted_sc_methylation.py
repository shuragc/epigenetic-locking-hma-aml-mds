#!/usr/bin/env python3
"""
Targeted compact download of single-cell DNA methylation datasets into
D:\onedrive\03-仓储\09_大件\{GSE}\测序数据\ without downloading multi-GB unneeded archives.

Batches (strictly ordered by scientific ROI / size):
  1. GSE87196: 122 true single-cell WGBS files (HSC, MPP, MLP0, CMP, GMP, CLP; ~131 MB)
  2. GSE255339: Plate 060320 94 single-cell CpG.cov.gz (40 DAC, 40 AZA, 14 Unt; ~562 MB)
  3. GSE87196: 8 deep 1000-cell WGBS normal myeloid trajectory (HSCbm, MPPbm, MLP0, CMP, GMP, MEP, Mono, Neut; ~450 MB)
  4. GSE255339: Plate 250620 94 single-cell CpG.cov.gz (40 DAC, 40 AZA, 14 Unt; ~650 MB)
"""
import os
import sys
import gzip
import time
import json
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

BASE = r"D:\onedrive\03-仓储\09_大件"
MANIFEST_OUT = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\phase0_sc_meth_download_manifest.json"

def load_filelist_sizes(path):
    sizes = {}
    with open(path, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("File\t"):
                parts = line.rstrip("\n").split("\t")
                if len(parts) >= 4:
                    sizes[parts[1]] = int(parts[3])
    return sizes

def extract_suppl_urls(series_matrix_gz):
    urls = []
    with gzip.open(series_matrix_gz, "rt", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if line.startswith("!Sample_supplementary_file"):
                vals = [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]
                for v in vals:
                    if v and v != "NONE" and v.startswith("ftp://"):
                        urls.append("https://" + v[len("ftp://"):])
    return urls

def download_one(item, max_retries=5):
    url, dest, expected_size, batch = item
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    if os.path.exists(dest):
        cur = os.path.getsize(dest)
        if expected_size is None or cur == expected_size:
            return (batch, os.path.basename(dest), "SKIP", cur)
    part = dest + ".part"
    for attempt in range(1, max_retries + 1):
        try:
            existing = os.path.getsize(part) if os.path.exists(part) else 0
            if expected_size and existing > expected_size:
                os.remove(part)
                existing = 0
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            if existing > 0:
                req.add_header("Range", f"bytes={existing}-")
            with urllib.request.urlopen(req, timeout=120) as resp:
                code = resp.getcode()
                mode = "ab" if (existing > 0 and code == 206) else "wb"
                if mode == "wb":
                    existing = 0
                with open(part, mode) as out:
                    while True:
                        chunk = resp.read(256 * 1024)
                        if not chunk:
                            break
                        out.write(chunk)
                        existing += len(chunk)
            if expected_size and existing != expected_size:
                raise IOError(f"Size mismatch {existing} != {expected_size}")
            if os.path.exists(dest):
                os.remove(dest)
            os.rename(part, dest)
            return (batch, os.path.basename(dest), "OK", existing)
        except Exception as e:
            if attempt == max_retries:
                return (batch, os.path.basename(dest), f"FAIL: {e}", 0)
            time.sleep(min(2 * attempt, 10))

def run_batch(batch_name, items, workers=4):
    total_mb = sum((x[2] or 0) for x in items) / 1e6
    print(f"\n=== [{batch_name}] {len(items)} files ({total_mb:.1f} MB) ===", flush=True)
    t0 = time.time()
    ok = skip = fail = 0
    done_bytes = 0
    results = []
    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(download_one, it) for it in items]
        for idx, fut in enumerate(as_completed(futs), 1):
            b, fn, status, sz = fut.result()
            results.append({"batch": b, "file": fn, "status": status, "bytes": sz})
            done_bytes += sz
            if status == "OK":
                ok += 1
            elif status == "SKIP":
                skip += 1
            else:
                fail += 1
                print(f"  [FAIL] {fn}: {status}", flush=True)
            if idx % 20 == 0 or idx == len(items):
                dt = max(time.time() - t0, 0.1)
                print(f"  [{batch_name}] {idx}/{len(items)} (ok={ok}, skip={skip}, fail={fail}, {done_bytes/1e6:.1f} MB in {dt:.0f}s)", flush=True)
    return results

def main():
    sizes87 = load_filelist_sizes(os.path.join(BASE, "GSE87196", "非测序数据", "filelist.txt"))
    urls87 = extract_suppl_urls(os.path.join(BASE, "GSE87196", "非测序数据", "GSE87196_series_matrix.txt.gz"))
    url87_map = {u.split("/")[-1]: u for u in urls87}

    sizes255 = load_filelist_sizes(os.path.join(BASE, "GSE255339", "非测序数据", "filelist.txt"))
    urls255 = extract_suppl_urls(os.path.join(BASE, "GSE255339", "非测序数据", "GSE255339-GPL24676_series_matrix.txt.gz"))
    url255_map = {u.split("/")[-1]: u for u in urls255}

    # Batch 1: GSE87196 single-cell WGBS (ncells == 1) for HSC, MPP, MLP0, CMP, GMP, CLP
    target_sc_cts = {"HSC", "MPP", "MLP0", "CMP", "GMP", "CLP"}
    b1 = []
    for fn, sz in sorted(sizes87.items()):
        parts = fn.split("_")
        if len(parts) >= 3 and parts[1] in target_sc_cts and parts[2] == "1":
            if fn in url87_map:
                dest = os.path.join(BASE, "GSE87196", "测序数据", "scWGBS", fn)
                b1.append((url87_map[fn], dest, sz, "GSE87196_scWGBS"))

    # Batch 2: GSE255339 Plate 060320 CpG.cov.gz (Unt, DAC, AZA)
    b2 = []
    for fn, sz in sorted(sizes255.items()):
        if "CpG.cov.gz" in fn and "_060320_" in fn and "_Neg_" not in fn:
            if fn in url255_map:
                dest = os.path.join(BASE, "GSE255339", "测序数据", "scDNAm_CpG", fn)
                b2.append((url255_map[fn], dest, sz, "GSE255339_P060320"))

    # Batch 3: GSE87196 1000-cell myeloid trajectory (1 representative donor per stage, preferring D1)
    want_1000 = ["HSCbm", "MPPbm", "HSC", "MPP", "MLP0", "CMP", "GMP", "MEP", "Mono", "Neut"]
    b3 = []
    seen_ct = set()
    for ct in want_1000:
        cands = [fn for fn in sorted(sizes87.keys()) if fn.split("_")[1] == ct and fn.split("_")[2] == "1000" and fn in url87_map]
        if cands:
            # pick D1 if available, else first
            pick = next((c for c in cands if "_D1_" in c), cands[0])
            dest = os.path.join(BASE, "GSE87196", "测序数据", "bulk1000_WGBS", pick)
            b3.append((url87_map[pick], dest, sizes87[pick], "GSE87196_1000cell"))
            seen_ct.add(ct)

    # Batch 4: GSE255339 Plate 250620 CpG.cov.gz (Unt, DAC, AZA)
    b4 = []
    for fn, sz in sorted(sizes255.items()):
        if "CpG.cov.gz" in fn and "_250620_" in fn and "_Neg_" not in fn:
            if fn in url255_map:
                dest = os.path.join(BASE, "GSE255339", "测序数据", "scDNAm_CpG", fn)
                b4.append((url255_map[fn], dest, sz, "GSE255339_P250620"))

    all_res = []
    for name, batch in [("Batch1_GSE87196_scWGBS", b1),
                        ("Batch2_GSE255339_P060320_CpG", b2),
                        ("Batch3_GSE87196_1000cell", b3),
                        ("Batch4_GSE255339_P250620_CpG", b4)]:
        all_res.extend(run_batch(name, batch, workers=4))
        with open(MANIFEST_OUT, "w", encoding="utf-8") as mf:
            json.dump(all_res, mf, indent=2)

    print("\nALL TARGETED SC METHYLATION DOWNLOADS COMPLETE!", flush=True)

if __name__ == "__main__":
    main()
