#!/usr/bin/env python3
"""Rerun the compare_families grouping on the uploaded search folders and dump, for every model, its locus group.
Checks that the group table reproduces the uploaded compare_families/<family>.tsv exactly."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paths import SUPP_INPUT, TREE_INPUT, BUILD
import csv, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "compare"))
import compare_families as cf2

S = os.path.join(SUPP_INPUT, "searches")
U = os.path.join(SUPP_INPUT, "compare_families")
FINAL = ["mt", "zip", "zip4L", "znt", "nramp", "nramp2", "nramp3", "pcs", "gsh", "gclm", "GST", "GPX", "abcc", "cu",
         "atp7", "atp7B", "serca", "pmca", "spca", "pi", "ferritinT", "AOXT", "HSPT", "METAL2", "ABCB6", "IRON",
         "IRON3", "FPN3"]
os.chdir(S)
keys = ["group", "family", "cls", "n_CW", "n_DP", "n_G", "flags", "id_CW_DP", "id_CW_G", "id_G_DP", "CW", "DP", "G"]
out = {}
for fam in FINAL:
    folders = cf2.FAMS[fam]
    missing = [f for f in folders if not os.path.isdir(f)]
    if missing:
        print(fam, "missing folders", missing); continue
    rows, tot, gid, M, ALT, alt_of, order = cf2.family(fam, folders, {})
    # compare with uploaded table
    up = list(csv.DictReader(open(f"{U}/{fam}.tsv"), delimiter="\t"))
    same = len(up) == len(rows) and all(str(r[k]) == u[k] for r, u in zip(rows, up) for k in keys)
    print(f"{fam:<10} groups {len(rows):>3}  models CW {tot['CW']} DP {tot['DP']} G {tot['G']}  matches upload: {same}")
    members = []
    for (g, m), grp in gid.items():
        members.append(dict(genome=g, model=m, group=grp))
    alts = []
    for i, d in enumerate(alt_of):
        for g, lst in d.items():
            for a, idt, cov in lst:
                alts.append(dict(genome=g, model=a, group=f"{fam}-{i + 1}", idt=round(idt, 1), cov=round(cov, 2)))
    unassigned_alt = {g: [a for a in ALT[g] if not any(x["genome"] == g and x["model"] == a for x in alts)] for g in ALT}
    out[fam] = dict(folders=folders, rows=rows, members=members, alts=alts, unassigned_alt=unassigned_alt)
json.dump(out, open(os.path.join(BUILD, "groups.json"), "w"))
