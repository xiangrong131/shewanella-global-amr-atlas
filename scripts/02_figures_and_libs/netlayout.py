# -*- coding: utf-8 -*-
"""
netlayout · 相似网络的『社区成团 + 团打包』布局(prep_island_net.py 与 prep_plasmid_net.py 共用)。
与文献的质粒相似网络同一做法(38383544 Fig 4: 每个社区单独布局成一团): ①社区内力导向 → 碰撞消解成紧凑的团(同一社区里大量节点几乎逐碱基相同, 力导向会把它们叠成一个点);
②各团按大小从大到小贪心摆放(与已摆各团相切、尽量靠近中心); ③无边的单点不进布局(坐标 NaN, 出图脚本按行排在底部)。全部固定种子, 同一输入同一输出。
节点半径(布局单位)由调用方给, 出图脚本按同一个半径画, 所以『不重叠』在图上成立。
"""
import networkx as nx
import numpy as np


def pack_cluster(Gr, members, rad_of, seed, spread=0.1, pull=0.002):
    members = list(members)
    if len(members) == 1:
        return {members[0]: np.zeros(2)}, rad_of(members[0])
    # 不用 Gr.subgraph(members): networkx 的子图视图在社区较小时按『节点集合』迭代(字符串哈希序, 随 PYTHONHASHSEED 变), 会让 spring_layout 的初始位置随进程变。
    # 这里按 members 的顺序新建图, 边按 Gr 里的插入顺序: 节点序与边序都与哈希种子无关。
    ms = set(members)
    sub = nx.Graph()
    sub.add_nodes_from(members)
    sub.add_edges_from((u, v, d) for u, v, d in Gr.edges(data=True) if u in ms and v in ms)
    pp = nx.spring_layout(sub, weight="weight", seed=seed, k=0.6 / np.sqrt(len(members)), iterations=600)
    xy = np.array([pp[m] for m in members], dtype=float)
    xy = xy - xy.mean(axis=0)
    xy = xy / (np.abs(xy).max() + 1e-12) * spread * np.sqrt(len(members))
    rad = np.array([rad_of(m) for m in members])
    rr = np.random.default_rng(seed)
    xy = xy + rr.normal(scale=1e-3, size=xy.shape)
    for it in range(4000):
        moved = 0.0
        for i in range(len(members)):
            d = xy - xy[i]
            dist = np.sqrt((d ** 2).sum(axis=1))
            need = rad + rad[i] + 0.004
            for j in np.where((dist < need) & (np.arange(len(members)) != i))[0]:
                if dist[j] < 1e-9:
                    continue
                push = (need[j] - dist[j]) / 2.0
                u = d[j] / dist[j]
                xy[j] += u * push
                xy[i] -= u * push
                moved += push
        xy -= pull * xy                              # 向质心的弱引力: 让团保持紧凑
        if moved < 1e-6:
            break
    xy = xy - xy.mean(axis=0)
    Rc = float((np.sqrt((xy ** 2).sum(axis=1)) + rad).max())
    return {m: xy[k] for k, m in enumerate(members)}, Rc


def pack_layout(Gr, cid, rad_of, seed, gap=0.012, spread=0.1, pull=0.002):
    """cid: {节点: 社区号}, 0 = 单点(无共享)。返回 {节点: (x, y)}(单点为 NaN)与 {节点: 半径}。"""
    ids = list(Gr.nodes())
    cl = {}
    for c_ in sorted({v for v in cid.values() if v != 0}):
        cl[c_] = pack_cluster(Gr, [n_ for n_ in ids if cid[n_] == c_], rad_of, seed, spread, pull)
    order_c = sorted(cl, key=lambda c_: (-len(cl[c_][0]), c_))
    centers = {}
    for k_, c_ in enumerate(order_c):
        Rc = cl[c_][1]
        if k_ == 0:
            centers[c_] = np.zeros(2)
            continue
        best = None
        for pc in order_c[:k_]:
            for ang in np.arange(0, 360, 3.0):
                for extra in (0.0, 0.03, 0.06, 0.1):
                    cand = centers[pc] + (cl[pc][1] + Rc + gap + extra) * np.array([np.cos(np.radians(ang)), np.sin(np.radians(ang))])
                    if all(np.hypot(*(cand - centers[q])) >= cl[q][1] + Rc + gap * 0.9 for q in order_c[:k_]):
                        key = (np.hypot(*cand), ang)
                        if best is None or key < best[0]:
                            best = (key, cand)
        centers[c_] = best[1]
    pos, rmap = {}, {}
    for c_ in cl:
        for m, xy_ in cl[c_][0].items():
            pos[m] = xy_ + centers[c_]
            rmap[m] = rad_of(m)
    for n_ in ids:
        if n_ not in pos:
            pos[n_] = np.array([float("nan"), float("nan")])
            rmap[n_] = rad_of(n_)
    return pos, rmap
