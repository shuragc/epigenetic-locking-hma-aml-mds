#!/usr/bin/env python3
"""Download Phase 2 External Validation Cohort GSE152710 (n=166 HR-MDS / sAML treated with Azacitidine)
cleanly into C:\omics_data_repos\GSE152710\ with HTTP Range resume."""
import os, time, urllib.request

BASE = r"C:\omics_data_repos\GSE152710"
FILES = [
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152710/matrix/GSE152710_series_matrix.txt.gz",
     os.path.join(BASE, "非测序数据", "GSE152710_series_matrix.txt.gz")),
    ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152710/suppl/GSE152710_Matrix_processed.tsv.gz",
     os.path.join(BASE, "测序数据", "GSE152710_Matrix_processed.tsv.gz")),
]

for url, dest in FILES:
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    req_h = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req_h, timeout=60) as rh:
        exp = int(rh.headers.get("Content-Length", "0"))
    if os.path.exists(dest) and exp > 0 and os.path.getsize(dest) == exp:
        print(f"[SKIP] {os.path.basename(dest)} ({exp/1e6:.2f} MB)", flush=True)
        continue
    part = dest + ".part"
    for att in range(1, 8):
        try:
            ex = os.path.getsize(part) if os.path.exists(part) else 0
            if exp and ex > exp:
                os.remove(part); ex = 0
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            if ex > 0:
                req.add_header("Range", f"bytes={ex}-")
            t0 = time.time()
            last_p = ex
            with urllib.request.urlopen(req, timeout=180) as resp:
                mode = "ab" if (ex > 0 and resp.getcode() == 206) else "wb"
                if mode == "wb": ex = 0
                with open(part, mode) as out:
                    while True:
                        c = resp.read(512 * 1024)
                        if not c: break
                        out.write(c); ex += len(c)
                        if ex - last_p >= 50 * 1024 * 1024:
                            spd = (ex - last_p) / max(time.time() - t0, 0.1) / 1024
                            print(f"  [PROG] {os.path.basename(dest)}: {ex/1e6:.1f}/{exp/1e6:.1f} MB ({spd:.0f} KB/s)", flush=True)
                            last_p = ex; t0 = time.time()
            if exp and ex != exp:
                raise IOError(f"Incomplete {ex} != {exp}")
            if os.path.exists(dest): os.remove(dest)
            os.rename(part, dest)
            print(f"[OK] {os.path.basename(dest)} ({ex/1e6:.2f} MB)", flush=True)
            break
        except Exception as e:
            print(f"[WARN] attempt {att} {os.path.basename(dest)}: {e}", flush=True)
            time.sleep(min(4 * att, 15))
print("DONE GSE152710 download!", flush=True)
