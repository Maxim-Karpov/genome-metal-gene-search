#!/usr/bin/env python3
"""
pcs_refs.py - a broad, non-redundant set of phytochelatin synthase (PCS, Pfam PF05023) references
from UniProt, to test where the short earthworm PCS class (g10320, g14001, g14063) comes from:
an early eukaryotic class, or a gene taken from bacteria.

Groups fetched (reference proteomes only, so one entry per sequenced genome):
  B  Bacteria                 one protein per genus, spread across phyla   (cap --bact, default 60)
  A  Archaea                  one per genus                                (cap 8)
  M  Metazoa (animals)        one per genus, spread across phyla           (cap --meta, default 45)
                              every annelid is kept (they carry the short class)
  E  other eukaryotes         one per genus, plants and fungi left out      (cap 20)
     (Arabidopsis, Chlamydomonas and fission yeast are already in the --ref set)
Accessions already in an earlier tree (--skip labels.tsv) are left out.
Within a genus the reviewed entry is preferred, then the length closest to the group's median.
Lengths outside 150-1100 aa (fragments, odd fusions) are dropped.

Output: pcs_extra.faa (headers  <group>_<phylum>_<genus>_<accession>) and a table of what was kept.
Use it with build_family_tree.py --extra P=pcs_extra.faa.

Run from gene_family_search ('general' env; needs internet, no other tools):
  python3 pcs_refs.py --skip tree_pcs/labels.tsv
"""
import argparse, collections, re, statistics, sys, time, urllib.parse, urllib.request

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument("--skip", help="labels.tsv of an earlier tree: its UniProt accessions are not repeated")
ap.add_argument("--bact", type=int, default=60)
ap.add_argument("--meta", type=int, default=45)
ap.add_argument("--out", default="pcs_extra.faa")
a = ap.parse_args()

U = ("https://rest.uniprot.org/uniprotkb/stream?format=tsv"
     "&fields=accession,reviewed,organism_name,lineage,length,sequence&query=")
PF = "xref:pfam-PF05023 AND keyword:KW-1185"
GROUPS = [  # tag, query, cap, keep-all rule
    ("B", f"{PF} AND taxonomy_id:2", a.bact, None),
    ("A", "xref:pfam-PF05023 AND taxonomy_id:2157", 8, None),
    ("M", f"{PF} AND taxonomy_id:33208", a.meta, "Annelida"),
    ("E", f"{PF} AND taxonomy_id:2759 NOT taxonomy_id:33208 NOT taxonomy_id:33090 NOT taxonomy_id:4751", 20, None),
]

skip = set()
if a.skip:
    for l in open(a.skip):
        m = re.search(r"[|_]([A-Z0-9]{6,10})$", l.split("\t")[0])
        if m: skip.add(m.group(1))

def fetch(q):
    url = U + urllib.parse.quote(q)
    for k in range(4):
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                return r.read().decode()
        except Exception as e:
            print(f"   retry {k + 1}: {e}", file=sys.stderr); time.sleep(5 * (k + 1))
    return ""

def phylum_of(lineage):
    """'Bacteria (superkingdom), Cyanobacteriota (phylum), ...' -> Cyanobacteriota.
    Falls back to the second lineage entry if ranks are not given."""
    parts = [p.strip() for p in lineage.split(",") if p.strip()]
    for p in parts:
        if p.endswith("(phylum)"): return p.replace("(phylum)", "").strip()
    names = [re.sub(r"\s*\(.*\)$", "", p) for p in parts if "cellular organisms" not in p]
    return names[1] if len(names) > 1 else (names[0] if names else "unknown")

def genus_of(org):
    w = org.replace("[", "").replace("]", "").split()
    return "_".join(w[:2]) if w and w[0] in ("Candidatus", "uncultured") else (w[0] if w else "x")

def clean(s): return re.sub(r"[^A-Za-z0-9]", "", s)[:14]

out, table = [], []
for tag, q, cap, keep_all in GROUPS:
    txt = fetch(q)
    rows = [l.split("\t") for l in txt.splitlines()[1:] if l.strip()]
    rows = [r for r in rows if len(r) >= 6 and r[0] not in skip and 150 <= int(r[4]) <= 1100 and "X" not in r[5]]
    if not rows:
        print(f"{tag}: no usable entries for: {q}"); continue
    med = statistics.median(int(r[4]) for r in rows)
    by_genus = {}
    for r in rows:
        acc, rev, org, lin, ln, seq = r[:6]
        g = genus_of(org); ph = phylum_of(lin)
        score = (0 if rev.lower().startswith("reviewed") else 1, abs(int(ln) - med))
        if g not in by_genus or score < by_genus[g][0]:
            by_genus[g] = (score, acc, org, ph, int(ln), seq, keep_all and keep_all in lin)
    # forced (e.g. annelids) first, then round-robin over phyla so no phylum swamps the set
    forced = [v for v in by_genus.values() if v[6]]
    rest = collections.defaultdict(list)
    for v in sorted(by_genus.values(), key=lambda v: v[0]):
        if not v[6]: rest[v[3]].append(v)
    chosen = list(forced)
    while len(chosen) < cap and any(rest.values()):
        for ph in sorted(rest, key=lambda p: -len(rest[p])):
            if rest[ph] and len(chosen) < cap:
                chosen.append(rest[ph].pop(0))
    for _, acc, org, ph, ln, seq, _f in chosen:
        lab = f"{tag}_{clean(ph)}_{clean(genus_of(org))}_{acc}"
        out.append(f">{lab} {org}\n{seq}\n")
        table.append((tag, ph, org, acc, ln))
    phyla = collections.Counter(v[3] for v in chosen)
    print(f"{tag}: {len(rows)} entries, {len(by_genus)} genera, kept {len(chosen)}: "
          + ", ".join(f"{p} {n}" for p, n in phyla.most_common()))

open(a.out, "w").write("".join(out))
with open(a.out.rsplit(".", 1)[0] + "_table.tsv", "w") as f:
    f.write("group\tphylum\torganism\taccession\tlength\n")
    for r in table: f.write("\t".join(map(str, r)) + "\n")
print(f"{len(out)} proteins -> {a.out} (table: {a.out.rsplit('.', 1)[0]}_table.tsv)")
