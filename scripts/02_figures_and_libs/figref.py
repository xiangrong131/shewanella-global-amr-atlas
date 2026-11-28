#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""figref — 在 atlas 真图库里找 / 核对 panel 的形态出处。

为什么有这个: 2026-09-23 用户指出"你会凭空造图形"(F3a 右侧马赛克 + 虚线, F4b 点堆 + 期望线, F4c 方块图)。
根因是我从"想表达的统计量"出发自己设计编码, 而不是从本领域真图已有的形态里选。
这个工具让"每个 panel 的形态必须能指到一张真图的某个 panel"变成可查的事。

    figref.py search 词1 词2 ...     在所有参考图的 panel(mark/问题/编码)里找同时含全部词的
    figref.py verify PMID 图号 panel 引文    核对: 该真图存在, 该 panel 存在, 其 mark 描述**逐字**含引文

读的是 atlas 的 modules/*.yaml(reference_figures)与 figure_cards/annotations/*.json,
口径与 figlib.py 相同(figlib 在 import 时就解析命令行, 不能当库用, 所以这里单独实现同一个读法)。
"""
import functools, glob, json, os, re, sys
import yaml

B = "${HOME}/1data/amr_atlas"
FC = os.path.join(B, "figure_cards")


def _annotations():
    out = {}
    for f in sorted(glob.glob(FC + "/annotations/*.json")):
        d = json.load(open(f))
        recs = d.get("annotations") if isinstance(d, dict) and "annotations" in d else [d]
        for r in recs or []:
            if isinstance(r, dict) and r.get("file"):
                out[r["file"]] = r
    return out


@functools.lru_cache(maxsize=None)          # 一次进程只解析一遍库: 门 R 每个元素要查两次, 不缓存时整链慢 7 分钟
def figures():
    """[(module, entry, panels)] —— 只取 reference_figures(同论文其它图不是形态依据)。
    返回的是缓存的同一个列表, 调用方只读不改。"""
    ann = _annotations()
    out = []
    for f in sorted(glob.glob(os.path.join(B, "modules", "*.yaml"))):
        d = yaml.safe_load(open(f))
        for e in d.get("reference_figures") or []:
            r = ann.get(os.path.basename(e["file"]), {})
            out.append((d["module_id"], e, e.get("panels") or r.get("panels") or []))
    return out


def _txt(p):
    enc = p.get("encodings") or {}
    return " ".join([str(p.get("mark", "")), str(p.get("question", "")),
                     " ".join("%s=%s" % (k, v) for k, v in enc.items())]).lower()


def search(words):
    words = [w.lower() for w in words]
    hits = []
    seen = set()
    for mod, e, pans in figures():
        for p in pans:
            if all(w in _txt(p) for w in words):
                key = (e.get("pmid"), e.get("label"), p.get("id"))
                if key in seen:
                    continue
                seen.add(key)
                hits.append((mod, e, p))
    return hits


def verify(pmid, label, panel, quote, field="mark"):
    """(ok, 说明)。ok 仅当: 真图存在 + panel 存在 + 该 panel 的 field 逐字含 quote。
    field = "mark"(字形本身) · "annotations_present"(叠加物: 椭圆、参考线、P 值括号……)
          · "encodings"(具体编码, 例如"缺失格画白": 只引 mark 会让"改了编码的同类图"蒙混过关)"""
    assert field in ("mark", "annotations_present", "encodings"), field
    cand = [(m, e, ps) for m, e, ps in figures() if str(e.get("pmid")) == str(pmid)]
    if not cand:
        return False, "库里没有 PMID %s 的参考图" % pmid
    cand2 = [(m, e, ps) for m, e, ps in cand if str(e.get("label", "")).strip() == label.strip()]
    if not cand2:
        return False, "PMID %s 有图, 但没有图号 %r (有: %s)" % (
            pmid, label, sorted({str(e.get("label")) for _, e, _ in cand}))
    for m, e, ps in cand2:
        for p in ps:
            if str(p.get("id")) == str(panel):
                v = p.get(field) or ""
                if isinstance(v, dict):
                    txt = " | ".join("%s=%s" % kv for kv in v.items())
                else:
                    txt = " | ".join(map(str, v)) if isinstance(v, list) else str(v)
                if quote in txt:
                    return True, "%s %s panel %s [%s]: %s" % (pmid, label, panel, field, txt[:70])
                return False, "panel %s 的 %s 不含引文 %r (实为 %r)" % (panel, field, quote, txt[:90])
    return False, "PMID %s %s 没有 panel %r" % (pmid, label, panel)


if __name__ == "__main__":
    if len(sys.argv) < 2 or sys.argv[1] not in ("search", "verify", "stats", "where", "panel"):
        sys.exit(__doc__)
    if sys.argv[1] == "stats":
        fs = figures()
        uf = {(str(e.get("pmid")), str(e.get("label"))) for _, e, _ in fs}
        up = {(str(e.get("pmid")), str(e.get("label")), str(p.get("id"))) for _, e, ps in fs for p in ps}
        # 同一张真图可被多个模块引用: 条目数 ≠ 真图数。对外只报去重后的数。
        print("不重复真图 %d 张 · 不重复 panel %d 个 (模块引用条目 %d 条, 含跨模块重复)" % (len(uf), len(up), len(fs)))
    elif sys.argv[1] == "panel":
        # figref.py panel PMID 图号 panel_id —— 打印这个 panel 的完整记录(mark/编码/标注物/问题)
        pm, lb, pid = sys.argv[2:5]
        for mod, e, pans in figures():
            if str(e.get("pmid")) == pm and str(e.get("label", "")).strip() == lb.strip():
                for q in pans:
                    if str(q.get("id")) == pid:
                        for k in ("mark", "question", "encodings", "annotations_present"):
                            print("  %-20s %s" % (k, q.get(k)))
    elif sys.argv[1] == "where":
        # figref.py where PMID [PMID ...] —— 列出这些真图的图号、文件与各 panel 的 mark
        want = set(sys.argv[2:])
        for mod, e, pans in figures():
            if str(e.get("pmid")) in want:
                print("PMID %s  %s  %s" % (e.get("pmid"), e.get("label"), e["file"]))
                for q in pans:
                    print("    panel %-8s %s" % (q.get("id"), str(q.get("mark"))[:95]))
    elif sys.argv[1] == "search":
        hs = search(sys.argv[2:])
        print("── 同时含 %s 的 panel: %d 个 ──" % (sys.argv[2:], len(hs)))
        for mod, e, p in hs[:40]:
            print("  PMID %-9s %-10s panel %-3s [%s] %s" % (
                e.get("pmid"), str(e.get("label"))[:10], p.get("id"), mod[:28], str(p.get("mark"))[:70]))
            if p.get("question"):
                print("      问: %s" % str(p.get("question"))[:130])
    else:
        ok, msg = verify(*sys.argv[2:7])
        print(("OK  " if ok else "FAIL") + " " + msg)
        sys.exit(0 if ok else 1)
