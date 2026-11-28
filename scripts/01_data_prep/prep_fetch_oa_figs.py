#!/usr/bin/env python3
"""按 PMID 取开放获取文献的主图(图像本身, 不是图注摘要)。

路线 = reference_figure_sourcing 的 Route B-bulk: Europe PMC 解 PMCID + fullTextXML 取图注 →
       PMC 文章页(curl+浏览器 UA)正则取 cdn blob → 逐图下载 → 魔数验真(404/captcha 页 rc=0 也会骗人)。
INPUT  命令行 PMID 列表
OUTPUT 04_figures/_lit_fetch/<PMID>/<label>__<file> + manifest.tsv(pmid·pmcid·label·license·file·bytes·caption)
"""
import re
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

OUT = Path("${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline/04_figures/_lit_fetch")
UA = {"User-Agent": "Mozilla/5.0 (X11; Linux x86_64) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/124.0 Safari/537.36"}
BLOB = re.compile(r"https://cdn\.ncbi\.nlm\.nih\.gov/pmc/blobs/[^\s\"'<>]+\.(?:jpg|jpeg|png|gif|tif)", re.I)


def get(url, binary=False, tries=4):
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=60) as r:
                b = r.read()
            return b if binary else b.decode("utf-8", "replace")
        except Exception as e:  # 瞬时失败必须重试, 不许当"这篇没图"
            last = e
            time.sleep(2 + 2 * i)
    raise RuntimeError(f"{url}: {last}")


def magic_ok(b):
    return b[:8].startswith(b"\x89PNG") or b[:3] == b"\xff\xd8\xff" or b[:4] == b"GIF8"


def one(pmid, man):
    q = urllib.parse.urlencode({"query": f"EXT_ID:{pmid} AND SRC:MED", "format": "json", "resultType": "core"})
    import json
    d = json.loads(get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/search?{q}"))
    res = d["resultList"]["result"]
    if not res or not res[0].get("pmcid"):
        print(f"{pmid}: 无 PMCID(非 PMC 全文)"); return
    r0 = res[0]
    pmcid, lic = r0["pmcid"], r0.get("license", "?")
    print(f"{pmid} {pmcid} {r0.get('journalTitle')} {r0.get('pubYear')} license={lic} | {r0.get('title','')[:70]}")
    xml = get(f"https://www.ebi.ac.uk/europepmc/webservices/rest/{pmcid}/fullTextXML")
    root = ET.fromstring(xml)
    figs = []
    for fg in root.iter("fig"):
        label = "".join((fg.findtext("label") or "").split()) or fg.get("id")
        cap = " ".join("".join(fg.find("caption").itertext()).split()) if fg.find("caption") is not None else ""
        href = None
        for g in fg.iter("graphic"):
            for k, v in g.attrib.items():
                if k.endswith("href"):
                    href = v
        if href:
            figs.append((label, cap, href))
    page = get(f"https://pmc.ncbi.nlm.nih.gov/articles/{pmcid}/")
    blobs = sorted(set(BLOB.findall(page)))
    by_base = {}
    for u in blobs:
        by_base.setdefault(re.sub(r"\.[A-Za-z]+$", "", u.rsplit("/", 1)[-1]).lower(), u)
    od = OUT / pmid
    od.mkdir(parents=True, exist_ok=True)
    print(f"  图注 {len(figs)} 张 · 页面 blob {len(blobs)} 个")
    for label, cap, href in figs:
        base = re.sub(r"\.[A-Za-z]+$", "", href).lower()
        url = by_base.get(base) or by_base.get(base + "_html") or next((v for k, v in by_base.items() if k.startswith(base) or base.startswith(k)), None)
        if not url:
            print(f"  ✗ {label}: 页面上没找到 {href}"); continue
        b = get(url, binary=True)
        if not magic_ok(b):
            print(f"  ✗ {label}: 魔数不是图像({len(b)} B)"); continue
        ext = ".png" if b[:4] == b"\x89PNG" else ".jpg"
        fn = f"{re.sub(r'[^A-Za-z0-9]+', '', label)}__{re.sub(r'[^A-Za-z0-9_-]+', '', base)[:40]}{ext}"
        (od / fn).write_bytes(b)
        man.append((pmid, pmcid, label, lic, f"{pmid}/{fn}", len(b), cap[:4000]))
        print(f"  ✓ {label}: {len(b)//1024} KB -> {fn}")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    man = []
    for pm in sys.argv[1:]:
        try:
            one(pm, man)
        except Exception as e:
            print(f"{pm}: ✗ {e}")
    mp = OUT / "manifest.tsv"
    keep = []
    done = {str(x) for x in sys.argv[1:]}
    if mp.exists():                       # 合并: 本次处理过的 PMID 整体替换, 其它保留(不追加重复行)
        for l in open(mp).read().splitlines()[1:]:
            if l.split("\t")[0] not in done:
                keep.append(l)
    with open(mp, "w") as fh:
        fh.write("pmid\tpmcid\tlabel\tlicense\tfile\tbytes\tcaption\n")
        for l in keep:
            fh.write(l + "\n")
        for r in man:
            fh.write("\t".join(str(x) for x in r) + "\n")
    print(f"manifest +{len(man)} 行 -> {mp}")
