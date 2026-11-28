#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Isolated R1 Harmonization Pipeline on Server2:
- Strictly READ-ONLY on ${SHEWANELLA_DATA_DIR:-./data}/
- Builds symlink shadow under ${SHEWANELLA_R1_DIR:-./r1_work}/r1_figs/shadow_v12/
- Excludes the 14 named intrinsic OXA-548-like alleles (blaOXA-1405/1406/1409/1411/1414/1415/1429/552)
  from acquired carriage in isolated copies of prep_f6.py and prep_resistome_landscape.py
- Regenerates ONLY affected figures: F2.pdf, S1.pdf, S2.pdf (+ 600 dpi PNGs)
- Outputs exact harmonized JSON summary for 4-way numeric reconciliation.
"""
import json, os, shutil, subprocess, sys

G = "${SHEWANELLA_DATA_DIR:-./data}"
V_ORIG = G + "/v12_pipeline"
BASE = "${SHEWANELLA_R1_DIR:-./r1_work}/r1_figs"
SHAD = BASE + "/shadow_v12"
os.makedirs(BASE, exist_ok=True)
if os.path.exists(SHAD):
    shutil.rmtree(SHAD)
os.makedirs(SHAD + "/03_results", exist_ok=True)
os.makedirs(SHAD + "/04_figures", exist_ok=True)
os.makedirs(SHAD + "/05_scripts", exist_ok=True)

# 1. Symlink all read-only top-level files/dirs in V_ORIG (except 03_results, 04_figures, 05_scripts)
for item in os.listdir(V_ORIG):
    if item in ("03_results", "04_figures", "05_scripts"):
        continue
    os.symlink(os.path.join(V_ORIG, item), os.path.join(SHAD, item))

# 2. Symlink all read-only 03_results subdirs EXCEPT f1r and f6 (which we recompute cleanly!)
for item in os.listdir(V_ORIG + "/03_results"):
    if item in ("f1r", "f6"):
        continue
    os.symlink(os.path.join(V_ORIG + "/03_results", item), os.path.join(SHAD + "/03_results", item))
os.makedirs(SHAD + "/03_results/f1r", exist_ok=True)
os.makedirs(SHAD + "/03_results/f6", exist_ok=True)

# 3. Symlink all scripts EXCEPT the 5 we patch/redirect to SHAD
PATCH_SCRIPTS = {"vstyle.py", "prep_f6.py", "prep_resistome_landscape.py", "fig_f2.py", "fig_s1.py", "fig_s2.py"}
for item in os.listdir(V_ORIG + "/05_scripts"):
    if item in PATCH_SCRIPTS:
        continue
    os.symlink(os.path.join(V_ORIG + "/05_scripts", item), os.path.join(SHAD + "/05_scripts", item))

def patch_paths(src):
    # Fail-closed path redirect: replace ALL occurrences of v12_pipeline with SHAD
    out = src.replace('T("v12_pipeline/03_results/f2/tips.tsv")', 'list(csv.DictReader(open(W + "/03_results/f2/tips.tsv", encoding="utf-8"), delimiter="\\t"))')
    out = out.replace('G + "/v12_pipeline', f'"{SHAD}')
    out = out.replace(V_ORIG, SHAD)
    assert "v12_pipeline" not in out, "ISOLATION VIOLATION: original v12 path still present!"
    return out

# 4. Patch vstyle.py so W points to SHAD (never touches V_ORIG!)
vstyle_src = open(V_ORIG + "/05_scripts/vstyle.py", encoding="utf-8").read()
vstyle_new = patch_paths(vstyle_src)
open(SHAD + "/05_scripts/vstyle.py", "w", encoding="utf-8").write(vstyle_new)

# 5. Patch prep_f6.py: redirect ALL paths to SHAD, add oxa548_named to intr, update 1182 assertion to 1196
OXA548_PATCH = 'intr |= {"blaOXA-1405", "blaOXA-1406", "blaOXA-1409", "blaOXA-1411", "blaOXA-1414", "blaOXA-1415", "blaOXA-1429", "blaOXA-552"}\n'
pf6_src = open(V_ORIG + "/05_scripts/prep_f6.py", encoding="utf-8").read()
pf6_new = patch_paths(pf6_src)
pf6_new = pf6_new.replace(
    'intr |= {g for g in {r["symbol"] for r in AMR} if g.startswith("qnrA")}',
    'intr |= {g for g in {r["symbol"] for r in AMR} if g.startswith("qnrA")}\n' + OXA548_PATCH.strip()
)
pf6_new = pf6_new.replace("== 1182,", "== 1196,")
open(SHAD + "/05_scripts/prep_f6.py", "w", encoding="utf-8").write(pf6_new)

# 6. Patch prep_resistome_landscape.py: redirect ALL paths to SHAD, add oxa548_named to intr, update 1182->1196 and 241->227 assertions
prl_src = open(V_ORIG + "/05_scripts/prep_resistome_landscape.py", encoding="utf-8").read()
prl_new = patch_paths(prl_src)
prl_new = prl_new.replace(
    'intr |= {g for g in {r["symbol"] for r in AMR} if g.startswith("qnrA")}',
    'intr |= {g for g in {r["symbol"] for r in AMR} if g.startswith("qnrA")}\n' + OXA548_PATCH.strip()
)
prl_new = prl_new.replace("== 1182,", "== 1196,")
prl_new = prl_new.replace("assert len(carriers) == 241", "assert len(carriers) == 227")
open(SHAD + "/05_scripts/prep_resistome_landscape.py", "w", encoding="utf-8").write(prl_new)

# 7. Patch fig_f2.py, fig_s1.py, fig_s2.py (ensuring zero reference to V_ORIG!)
for fn in ("fig_f2.py", "fig_s1.py", "fig_s2.py"):
    fsrc = open(f"{V_ORIG}/05_scripts/{fn}", encoding="utf-8").read()
    open(f"{SHAD}/05_scripts/{fn}", "w", encoding="utf-8").write(patch_paths(fsrc))

env = os.environ.copy()
env["PYTHONPATH"] = SHAD + "/05_scripts"
env["PYTHONHASHSEED"] = "0"
PY = "${CONDA_PREFIX:-/opt/conda}/bin/python3"

for sc in ("prep_f6.py", "prep_resistome_landscape.py", "fig_f2.py", "fig_s1.py", "fig_s2.py"):
    print(f"=== RUNNING {sc} ===")
    res = subprocess.run([PY, f"{SHAD}/05_scripts/{sc}"], env=env, capture_output=True, text=True)
    print(res.stdout[-1200:])
    if res.returncode != 0:
        print("STDERR:", res.stderr[-1500:])
        sys.exit(res.returncode)

# Verify regenerated PDFs and dump harmonized stats
f6_st = json.load(open(SHAD + "/03_results/f6/F6_stats.json"))
f1r_st = json.load(open(SHAD + "/03_results/f1r/stats.json"))
f1r_conc = json.load(open(SHAD + "/03_results/f1r/concentration.json"))
out_summary = dict(f6_stats=f6_st, f1r_stats=f1r_st, f1r_concentration=f1r_conc)
json.dump(out_summary, open(BASE + "/harmonized_f1r_f6_summary.json", "w"), indent=2, ensure_ascii=False)
print("=== HARMONIZED COMPLETE ===")
print("F6 zero (of 1431):", f6_st["zero"], "n_acquired_hits:", f6_st["n_acquired_hits"])
print("F1R carriers (of 1319):", f1r_st["n_carriers"], "bins:", f1r_st["bins"])
print("F1R concentration:", json.dumps(f1r_conc))
print("Generated figs:", sorted(os.listdir(SHAD + "/04_figures")))
