#!/usr/bin/env python3
"""Download 52 individual GSE274997 Bismark .cov.gz files in parallel (4 workers)
into D:\onedrive\03-仓储\09_大件\GSE274997\测序数据\bismark_cov\ with HTTP Range resume."""
import os, gzip, time, urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed

BASE = r"D:\onedrive\03-仓储\09_大件\GSE274997"
DEST_DIR = os.path.join(BASE, "测序数据", "bismark_cov")
os.makedirs(DEST_DIR, exist_ok=True)

sizes = {}
with open(os.path.join(BASE, "非测序数据", "filelist.txt"), "r", encoding="utf-8", errors="ignore") as f:
    for line in f:
        if line.startswith("File\t"):
            p = line.rstrip("\n").split("\t")
            sizes[p[1]] = int(p[3])

urls = []
with gzip.open(os.path.join(BASE, "非测序数据", "GSE274997_series_matrix.txt.gz"), "rt", encoding="utf-8", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_supplementary_file"):
            for v in [x.strip('"') for x in line.rstrip("\n").split("\t")[1:]]:
                if v.startswith("ftp://"):
                    urls.append("https://" + v[len("ftp://"):])

items = []
for u in urls:
    fn = u.split("/")[-1]
    items.append((u, os.path.join(DEST_DIR, fn), sizes.get(fn)))

def dl(it):
    url, dest, exp = it
    if os.path.exists(dest) and (exp is None or os.path.getsize(dest) == exp):
        return (os.path.basename(dest), "SKIP", os.path.getsize(dest))
    part = dest + ".part"
    for att in range(1, 6):
        try:
            ex = os.path.getsize(part) if os.path.exists(part) else 0
            if exp and ex > exp:
                os.remove(part); ex = 0
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            if ex > 0:
                req.add_header("Range", f"bytes={ex}-")
            with urllib.request.urlopen(req, timeout=180) as resp:
                mode = "ab" if (ex > 0 and resp.getcode() == 206) else "wb"
                if mode == "wb": ex = 0
                with open(part, mode) as out:
                    while True:
                        c = resp.read(256 * 1024)
                        if not c: break
                        out.write(c); ex += len(c)
            if exp and ex != exp:
                raise IOError(f"got {ex} != {exp}")
            if os.path.exists(dest): os.remove(dest)
            os.rename(part, dest)
            return (os.path.basename(dest), "OK", ex)
        except Exception as e:
            if att == 5:
                return (os.path.basename(dest), f"FAIL: {e}", 0)
            time.sleep(min(3 * att, 12))

print(f"Downloading {len(items)} GSE274997 Bismark cov.gz files ({sum(x[2] or 0 for x in items)/1e6:.1f} MB) with 4 workers...", flush=True)
t0 = time.time()
ok = skip = fail = total_b = 0
with ThreadPoolExecutor(max_workers=4) as ex:
    futs = [ex.submit(dl, it) for it in items]
    for i, fut in enumerate(as_completed(futs), 1):
        fn, st, sz = fut.result()
        total_b += sz
        if st == "OK": ok += 1
        elif st == "SKIP": skip += 1
        else:
            fail += 1
            print(f"  [FAIL] {fn}: {st}", flush=True)
        if i % 8 == 0 or i == len(items):
            print(f"  [GSE274997] {i}/{len(items)} (ok={ok}, skip={skip}, fail={fail}, {total_b/1e6:.1f} MB in {time.time()-t0:.0f}s)", flush=True)
print("DONE GSE274997 Bismark downloads!", flush=True)
