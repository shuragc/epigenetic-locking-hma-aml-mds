#!/usr/bin/env python3
"""
Download Priority 1 open-access GEO datasets and platform annotations
into D:\\onedrive\\03-仓储\\09_大件 following existing repo conventions.
Ordered smallest-to-largest so critical metadata & compact matrices land first.
Supports HTTP Range resume and polite 2-worker concurrency.
"""

import os
import json
import time
import urllib.request
from datetime import datetime
from concurrent.futures import ThreadPoolExecutor, as_completed

REPO_ROOT = r"D:\onedrive\03-仓储\09_大件"
PROJECT_LOG = r"d:\onedrive\01-研究\2026-34 methylation_mRNA\results\phase0_download_manifest.json"

# Ordered smallest -> largest so fast matrices & annotations finish immediately!
# (dataset_folder, subdir, url, filename)
DOWNLOAD_TASKS = [
    # --- TIER A: Tiny metadata, filelists & annotations (<2 MB) ---
    ("GSE175758", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE175nnn/GSE175758/matrix/GSE175758_series_matrix.txt.gz", "GSE175758_series_matrix.txt.gz"),
    ("GSE158067", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE158nnn/GSE158067/matrix/GSE158067-GPL11154_series_matrix.txt.gz", "GSE158067-GPL11154_series_matrix.txt.gz"),
    ("GSE158067", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE158nnn/GSE158067/matrix/GSE158067-GPL24247_series_matrix.txt.gz", "GSE158067-GPL24247_series_matrix.txt.gz"),
    ("GSE158067", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE158nnn/GSE158067/matrix/GSE158067-GPL24676_series_matrix.txt.gz", "GSE158067-GPL24676_series_matrix.txt.gz"),
    ("GSE158067", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE158nnn/GSE158067/suppl/GSE158067_scDNAme_cell_metadata.xlsx", "GSE158067_scDNAme_cell_metadata.xlsx"),
    ("GSE158067", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE158nnn/GSE158067/suppl/GSE158067_scRNA_cell_metadata.xlsx", "GSE158067_scRNA_cell_metadata.xlsx"),
    ("GSE158067", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE158nnn/GSE158067/suppl/GSE158067_scRNA_filename_key_to_scDNAme.csv.gz", "GSE158067_scRNA_filename_key_to_scDNAme.csv.gz"),
    ("GSE274999", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE274nnn/GSE274999/matrix/GSE274999_series_matrix.txt.gz", "GSE274999_series_matrix.txt.gz"),
    ("GSE274997", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE274nnn/GSE274997/matrix/GSE274997_series_matrix.txt.gz", "GSE274997_series_matrix.txt.gz"),
    ("GSE274997", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE274nnn/GSE274997/suppl/filelist.txt", "filelist.txt"),
    ("GSE256394", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE256nnn/GSE256394/matrix/GSE256394_series_matrix.txt.gz", "GSE256394_series_matrix.txt.gz"),
    ("GSE220518", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE220nnn/GSE220518/matrix/GSE220518_series_matrix.txt.gz", "GSE220518_series_matrix.txt.gz"),
    ("GSE87195", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE87nnn/GSE87195/matrix/GSE87195_series_matrix.txt.gz", "GSE87195_series_matrix.txt.gz"),
    ("GSE87196", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE87nnn/GSE87196/matrix/GSE87196_series_matrix.txt.gz", "GSE87196_series_matrix.txt.gz"),
    ("GSE87196", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE87nnn/GSE87196/suppl/filelist.txt", "filelist.txt"),
    ("GSE255339", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255339/matrix/GSE255339-GPL18573_series_matrix.txt.gz", "GSE255339-GPL18573_series_matrix.txt.gz"),
    ("GSE255339", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255339/matrix/GSE255339-GPL24676_series_matrix.txt.gz", "GSE255339-GPL24676_series_matrix.txt.gz"),
    ("GSE255339", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255339/suppl/filelist.txt", "filelist.txt"),
    ("GSE319444", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE319nnn/GSE319444/matrix/GSE319444-GPL20301_series_matrix.txt.gz", "GSE319444-GPL20301_series_matrix.txt.gz"),
    ("GSE319444", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE319nnn/GSE319444/matrix/GSE319444-GPL24676_series_matrix.txt.gz", "GSE319444-GPL24676_series_matrix.txt.gz"),
    ("GSE319444", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE319nnn/GSE319444/suppl/filelist.txt", "filelist.txt"),
    ("GSE281087", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE281nnn/GSE281087/matrix/GSE281087-GPL20301_series_matrix.txt.gz", "GSE281087-GPL20301_series_matrix.txt.gz"),
    ("GSE281087", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE281nnn/GSE281087/matrix/GSE281087-GPL24676_series_matrix.txt.gz", "GSE281087-GPL24676_series_matrix.txt.gz"),
    ("GSE281087", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE281nnn/GSE281087/suppl/filelist.txt", "filelist.txt"),
    ("GSE319447", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE319nnn/GSE319447/matrix/GSE319447-GPL20301_series_matrix.txt.gz", "GSE319447-GPL20301_series_matrix.txt.gz"),
    ("GSE319447", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE319nnn/GSE319447/matrix/GSE319447-GPL24676_series_matrix.txt.gz", "GSE319447-GPL24676_series_matrix.txt.gz"),
    ("GSE319447", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE319nnn/GSE319447/suppl/filelist.txt", "filelist.txt"),

    # --- TIER B: Compact processed matrices (1 - 15 MB) ---
    ("GSE87195", "测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE87nnn/GSE87195/suppl/GSE87195_rnaseq_ensT_all.csv.gz", "GSE87195_rnaseq_ensT_all.csv.gz"),
    ("GSE255339", "测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255339/suppl/GSE255339_TE_and_gene_counts_060320.txt.gz", "GSE255339_TE_and_gene_counts_060320.txt.gz"),
    ("GSE255339", "测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255339/suppl/GSE255339_TE_and_gene_counts_220331.txt.gz", "GSE255339_TE_and_gene_counts_220331.txt.gz"),
    ("GSE255339", "测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE255nnn/GSE255339/suppl/GSE255339_TE_and_gene_counts_250620.txt.gz", "GSE255339_TE_and_gene_counts_250620.txt.gz"),
    ("GSE158067", "测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE158nnn/GSE158067/suppl/GSE158067_gene_exp_mtx.txt.gz", "GSE158067_gene_exp_mtx.txt.gz"),
    ("GSE274999", "测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE274nnn/GSE274999/suppl/GSE274999_oralAZA-STAR-counts.txt.gz", "GSE274999_oralAZA-STAR-counts.txt.gz"),
    ("GSE220518", "测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE220nnn/GSE220518/suppl/GSE220518_count_MDS.tar.gz", "GSE220518_count_MDS.tar.gz"),
    ("GSE63270", "测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63270/matrix/GSE63270_series_matrix.txt.gz", "GSE63270_series_matrix.txt.gz"),

    # --- TIER C: Essential 450K annotation + Medium methylation matrices (60 - 290 MB) ---
    ("GPL13534", "非测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL13nnn/GPL13534/suppl/GPL13534_HumanMethylation450_15017482_v.1.1.csv.gz", "GPL13534_HumanMethylation450_15017482_v.1.1.csv.gz"),
    ("GSE40870", "测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE40nnn/GSE40870/matrix/GSE40870_series_matrix.txt.gz", "GSE40870_series_matrix.txt.gz"),
    ("GSE63409", "测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63409/matrix/GSE63409_series_matrix.txt.gz", "GSE63409_series_matrix.txt.gz"),
    ("GSE158067", "测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE158nnn/GSE158067/suppl/GSE158067_all_CpG_meth.csv.gz", "GSE158067_all_CpG_meth.csv.gz"),

    # --- TIER D: Larger matrices (578 MB - 1.8 GB) ---
    ("GSE175758", "测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE175nnn/GSE175758/suppl/GSE175758_GEO_processed.txt.gz", "GSE175758_GEO_processed.txt.gz"),
    ("GSE256394", "测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE256nnn/GSE256394/suppl/GSE256394_BMIQ_all.tsv.gz", "GSE256394_BMIQ_all.tsv.gz"),
    ("GSE274997", "测序数据", "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE274nnn/GSE274997/suppl/GSE274997_RAW.tar", "GSE274997_RAW.tar"),
]

def get_remote_size(url):
    req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=30) as resp:
        cl = resp.headers.get("Content-Length")
        return int(cl) if cl and cl.isdigit() else None

def download_one(task):
    folder, subdir, url, fname = task
    out_dir = os.path.join(REPO_ROOT, folder, subdir)
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, fname)
    part_path = out_path + ".part"

    for attempt in range(4):
        try:
            remote_len = get_remote_size(url)
            if os.path.exists(out_path) and remote_len is not None and os.path.getsize(out_path) == remote_len:
                return {"folder": folder, "file": fname, "path": out_path, "bytes": remote_len, "status": "already_complete"}

            existing = os.path.getsize(part_path) if os.path.exists(part_path) else 0
            if remote_len is not None and existing > remote_len:
                existing = 0

            headers = {"User-Agent": "Mozilla/5.0"}
            mode = "wb"
            if existing > 0 and remote_len is not None:
                headers["Range"] = f"bytes={existing}-"
                mode = "ab"

            req = urllib.request.Request(url, headers=headers)
            t0 = time.time()
            with urllib.request.urlopen(req, timeout=60) as resp:
                # If server ignored Range (returned 200 instead of 206), restart cleanly
                if resp.status == 200 and existing > 0:
                    existing = 0
                    mode = "wb"
                written = existing
                next_log = existing + 50 * 1024 * 1024
                with open(part_path, mode) as fh:
                    while True:
                        chunk = resp.read(256 * 1024)
                        if not chunk:
                            break
                        fh.write(chunk)
                        written += len(chunk)
                        if remote_len and remote_len >= 50 * 1024 * 1024 and written >= next_log:
                            dt = time.time() - t0
                            spd = (written - existing) / 1e3 / max(dt, 0.1)
                            print(f"  [PROG] {folder}/{fname}: {written/1e6:.1f}/{remote_len/1e6:.1f} MB ({spd:.0f} KB/s)", flush=True)
                            next_log = written + 50 * 1024 * 1024

            if remote_len is not None and written != remote_len:
                raise IOError(f"Incomplete download: got {written}, expected {remote_len}")
            os.replace(part_path, out_path)
            dt = time.time() - t0
            print(f"[OK] {folder}/{fname} ({written/1e6:.2f} MB in {dt:.1f}s)", flush=True)
            return {"folder": folder, "file": fname, "path": out_path, "bytes": written, "status": "downloaded", "seconds": round(dt, 1)}
        except Exception as e:
            print(f"[WARN] attempt {attempt+1} for {folder}/{fname}: {e}", flush=True)
            time.sleep(3 * (attempt + 1))

    return {"folder": folder, "file": fname, "path": out_path, "bytes": 0, "status": "failed"}

def main():
    os.makedirs(os.path.dirname(PROJECT_LOG), exist_ok=True)
    print(f"=== Ordered Priority-1 GEO Download ({len(DOWNLOAD_TASKS)} files) at {datetime.now().isoformat()} ===", flush=True)
    results = []
    # Execute strictly in order with 2 parallel workers so Tier A/B/C finish quickly before Tier D
    with ThreadPoolExecutor(max_workers=2) as ex:
        futs = []
        # Run Tier A+B+C first (first 39 tasks), then Tier D
        for t in DOWNLOAD_TASKS:
            futs.append(ex.submit(download_one, t))
        for f in futs:
            results.append(f.result())

    with open(PROJECT_LOG, "w", encoding="utf-8") as fh:
        json.dump({"timestamp": datetime.now().isoformat(), "results": results}, fh, indent=2, ensure_ascii=False)

    ok = sum(1 for r in results if r["status"] in ("downloaded", "already_complete"))
    tot_mb = sum(r["bytes"] for r in results) / 1e6
    print(f"\n=== ALL DONE: {ok}/{len(results)} succeeded | Total {tot_mb:.1f} MB ===", flush=True)
    for r in results:
        if r["status"] not in ("downloaded", "already_complete"):
            print("  FAILED:", r, flush=True)

if __name__ == "__main__":
    main()
