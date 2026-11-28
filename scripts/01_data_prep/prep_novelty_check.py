# -*- coding: utf-8 -*-
"""prep_novelty_check.py — 稿件新颖性核对用: 取竞品论文的摘要与(开放获取时)全文里讲「遗传环境 / 可动元件」的句子。

INPUT : Europe PMC REST(网络)。PMID 列表写在下面 PAPERS。
OUTPUT: 03_results/novelty_check/abstracts.tsv  (pmid, year, journal, title, pmcid, oa, abstract)
        03_results/novelty_check/fulltext_hits.txt (开放获取全文里命中关键词的句子, 每篇至多 MAXHIT 句)
目的  : 回答「审稿人会不会觉得这个稿件新」时, 不凭图注与记忆, 直接读竞品自己怎么说。
只读网络、只写上面两个文件, 不动任何已有产物。
"""
import io
import json
import os
import re
import sys
import time
import urllib.parse
import urllib.request

ROOT = os.environ.get("V12_ROOT", "${SHEWANELLA_DATA_DIR:-./data}/v12_pipeline")
OUT = os.path.join(ROOT, "03_results", "novelty_check")
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest"
PAPERS = [
    ("40471180", "Dong 2025 Microb Genom: 638 Shewanella genomes, OXA-48-like"),
    ("41984096", "AAC 2026: S. algae 264 genomes, 29-kb resistance island"),
    ("36925471", "Genus comparative genomics (Front Microbiol 2023?)"),
    ("38413855", "S. xiamenensis pan-genome (mobile elements)"),
    ("40569748", "AAC 2025: SXT/R391 ICEs in Shewanella"),
    ("39417074", "Front Microbiol 2024: S. algae global genomes"),
    ("q:TITLE:\"Multilocus sequence typing of Shewanella algae isolates\"", "Martin-Rodriguez 2019 FEMS Microbiol Ecol: S. algae MLST (looked up by title)"),
    ("q:TITLE:\"Shewanella\" AND (TITLE:\"MLST\" OR TITLE:\"multilocus sequence\") AND PUB_YEAR:[2020 TO 2026]", "other Shewanella MLST papers 2020-2026 (by title)"),
]
KEY = re.compile(
    r"(genetic (context|environment)|flank|upstream|downstream|insertion sequence|\bIS\d|mobile genetic|"
    r"transpos|integron|\bICE\b|island|plasmid|chromosom|vertical|horizontal|progenitor|origin of)",
    re.I,
)
MUST = re.compile(r"(OXA|oxa)", re.I)
MAXHIT = 28


def get(url, tries=3):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "novelty-check/1.0"})
            with urllib.request.urlopen(req, timeout=60) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:  # noqa: BLE001
            err = e
            time.sleep(2 + 2 * i)
    raise RuntimeError("fetch failed: %s (%s)" % (url, err))


def meta(key):
    """key = PMID, or 'q:<Europe PMC query>' -> all matches (list)."""
    if key.startswith("q:"):
        q = urllib.parse.quote(key[2:])
        n = 6
    else:
        q = urllib.parse.quote("EXT_ID:%s AND SRC:MED" % key)
        n = 1
    j = json.loads(get("%s/search?query=%s&format=json&resultType=core&pageSize=%d" % (EPMC, q, n)))
    return j.get("resultList", {}).get("result", [])


def sentences(xml):
    t = re.sub(r"<(script|style).*?</\1>", " ", xml, flags=re.S)
    t = re.sub(r"</(p|title|sec|caption)>", ".\n", t)
    t = re.sub(r"<[^>]+>", " ", t)
    t = re.sub(r"&[a-z]+;", " ", t)
    t = re.sub(r"[ \t]+", " ", t)
    for para in t.split("\n"):
        for s in re.split(r"(?<=[.!?])\s+(?=[A-Z])", para.strip()):
            s = s.strip()
            if len(s) > 40:
                yield s


def main():
    os.makedirs(OUT, exist_ok=True)
    rows, hits = [], io.StringIO()
    for key, note in PAPERS:
        try:
            ms = meta(key)
        except Exception as e:  # noqa: BLE001
            rows.append((key, "", "", "FETCH_FAILED " + str(e)[:80], "", "", ""))
            continue
        if not ms:
            rows.append((key, "", "", "NO_MATCH", "", "", ""))
            continue
        for m in ms:
            pmid = m.get("pmid") or m.get("id") or key
            title = (m.get("title") or "").strip()
            ab = re.sub(r"<[^>]+>", "", m.get("abstractText") or "").strip()
            pmc = m.get("pmcid") or ""
            oa = m.get("isOpenAccess") or ""
            rows.append((pmid, m.get("pubYear", ""), m.get("journalTitle", ""), title, pmc, oa, ab))
            hits.write("\n===== %s | %s | %s =====\n" % (pmid, note, title))
            if key.startswith("q:"):
                hits.write("(title-search hit; fulltext not scanned)\n")
                continue
            if pmc and oa == "Y":
                try:
                    xml = get("%s/%s/fullTextXML" % (EPMC, pmc))
                except Exception as e:  # noqa: BLE001
                    hits.write("(fulltext fetch failed: %s)\n" % str(e)[:100])
                    continue
                n = 0
                for s in sentences(xml):
                    if KEY.search(s) and MUST.search(s):
                        hits.write("- " + s[:420] + "\n")
                        n += 1
                        if n >= MAXHIT:
                            break
                hits.write("(%d sentences shown; fulltext chars %d)\n" % (n, len(xml)))
            else:
                hits.write("(no open-access fulltext via Europe PMC: pmcid=%s oa=%s)\n" % (pmc, oa))
    with io.open(os.path.join(OUT, "abstracts.tsv"), "w", encoding="utf-8") as f:
        f.write("pmid\tyear\tjournal\ttitle\tpmcid\toa\tabstract\n")
        for r in rows:
            f.write("\t".join(str(x).replace("\t", " ").replace("\n", " ") for x in r) + "\n")
    with io.open(os.path.join(OUT, "fulltext_hits.txt"), "w", encoding="utf-8") as f:
        f.write(hits.getvalue())
    print("wrote", OUT, "papers", len(rows))


if __name__ == "__main__":
    sys.exit(main())
