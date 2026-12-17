#!/usr/bin/env python3
"""Finish remaining bytes of GSE152710_Matrix_processed.tsv.gz using 4 parallel HTTP Range
workers, concatenate cleanly onto existing .part, verify exact size (663,570,620) & gzip header."""
import os, gzip, time, urllib.request
from concurrent.futures import ThreadPoolExecutor

URL  = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE152nnn/GSE152710/suppl/GSE152710_Matrix_processed.tsv.gz"
DEST = r"C:\omics_data_repos\GSE152710\测序数据\GSE152710_Matrix_processed.tsv.gz"
PART = DEST + ".part"
TOTAL = 663570620

if os.path.exists(DEST) and os.path.getsize(DEST) == TOTAL:
    print("Already complete!")
    raise SystemExit(0)

cur = os.path.getsize(PART) if os.path.exists(PART) else 0
rem = TOTAL - cur
print(f"Resuming {rem/1e6:.2f} MB ({cur} -> {TOTAL}) across 4 Range workers...", flush=True)

n_workers = 4
chunk_sz = (rem + n_workers - 1) // n_workers
ranges = []
for i in range(n_workers):
    s = cur + i * chunk_sz
    e = min(TOTAL - 1, s + chunk_sz - 1)
    if s <= e:
        ranges.append((i, s, e, f"{PART}.seg{i}"))

def fetch_seg(args):
    idx, s, e, seg_path = args
    exp = e - s + 1
    for att in range(1, 6):
        try:
            have = os.path.getsize(seg_path) if os.path.exists(seg_path) else 0
            if have == exp:
                return (idx, "SKIP", exp)
            if have > exp:
                os.remove(seg_path); have = 0
            req = urllib.request.Request(URL, headers={"User-Agent": "Mozilla/5.0", "Range": f"bytes={s + have}-{e}"})
            t0 = time.time()
            with urllib.request.urlopen(req, timeout=180) as resp:
                mode = "ab" if (have > 0 and resp.getcode() == 206) else "wb"
                if mode == "wb": have = 0
                with open(seg_path, mode) as out:
                    while True:
                        b = resp.read(256 * 1024)
                        if not b: break
                        out.write(b); have += len(b)
            if have != exp:
                raise IOError(f"seg{idx} got {have} != {exp}")
            print(f"  [OK] seg{idx}: {exp/1e6:.2f} MB in {time.time()-t0:.1f}s", flush=True)
            return (idx, "OK", exp)
        except Exception as exc:
            print(f"  [WARN] seg{idx} att {att}: {exc}", flush=True)
            time.sleep(2 * att)
    raise RuntimeError(f"seg{idx} failed")

with ThreadPoolExecutor(max_workers=n_workers) as ex:
    list(ex.map(fetch_seg, ranges))

# Append segments in strict order onto PART
with open(PART, "ab") as out:
    for _, _, _, seg_path in ranges:
        with open(seg_path, "rb") as inp:
            while True:
                b = inp.read(4 * 1024 * 1024)
                if not b: break
                out.write(b)
        os.remove(seg_path)

final_sz = os.path.getsize(PART)
assert final_sz == TOTAL, f"Final size mismatch: {final_sz} != {TOTAL}"
os.rename(PART, DEST)
# Verify valid gzip stream by reading first line
with gzip.open(DEST, "rt", errors="ignore") as gz:
    hdr = gz.readline().strip()
print(f"[VERIFIED] {DEST} ({final_sz/1e6:.2f} MB) | header cols: {len(hdr.split())}", flush=True)
