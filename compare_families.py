#!/usr/bin/env python3
"""compare_families.py - line up the gene-family models of CW, DP and G and flag every difference.

For each family, the models of the three genomes (<family>_CW, _DP, _G folders made by mt_genome_search.py) are
compared protein against protein (Biopython local alignment, BLOSUM62; stops are aligned as X). Reciprocal best hits
between genomes that are >= 75% identical join models into groups (one group = one locus); a model without a
reciprocal partner joins the group of its best hit if that match is >= 85% identical over >= 50% of the shorter
protein (extra copies, fragments), otherwise it stands alone.

Each group is classed by its copy number in the three genomes:
   same            CW = DP = G
   CW differs      G matches DP   -> candidate lineage-B or mine-site difference
   DP differs      G matches CW   -> DP-specific (assembly or DP worm)
   G differs       CW matches DP  -> G-specific
   all differ
and flagged:
   fragment        a member is < 60% of the length of the longest member
   tandem         two copies in one genome on the same chromosome < 200 kb apart (with --agp: on different contigs
                   or the same one; a copy on a different contig is the pattern of a haplotig left in the assembly)
   chrom differs   the members sit on different chromosomes in different genomes
   stops differ    some members have internal stops and others do not; stops in two genomes that fall on the same
                   aligned codon are reported as shared (a stop shared by two independent assemblies is real)
For a genome missing from a group, its nearest model (in any group) is shown, so split models and stop-ridden copies
that failed to join can be told apart from real absences.

Models found on unplaced contigs (run_unplaced_families.sh -> <family>_<genome>_unpl) are added when present; they
count towards copy number only where that genome has no copy on its chromosomes (otherwise they are flagged as an
extra copy on an unplaced contig, which is usually a haplotig). Models from the other haplotype (run_unplaced_families.sh
CWalt <hap2> or Galt <purged haplotigs> -> <family>_<genome>alt_unpl) are not counted; they are listed for a genome
that has fewer copies than the others, so a gene missing from the primary assembly but carried on the other
haplotype is visible. For a genome that is the odd one out in a group (copy number or stops), the other haplotype's
count is always given, even when 0: two copies on both haplotypes point to a real duplication, two copies on one
haplotype and none on the other to both alleles assembled into one haplotype.

Writes compare_families/<family>.tsv and compare_families/summary.tsv (groups that are not 'same', or carry a flag)
and prints the summary. Needs Biopython. Run in gene_family_search:
  python3 compare_families.py                                     # all families
  python3 compare_families.py ferritin atp7B                      # only these
  python3 compare_families.py --agp CW=CW.agp --agp G=G.agp       # contig of every model (RagTag scaffold AGPs)
"""
import argparse, csv, os, re
from Bio import Align
from Bio.Align import substitution_matrices

FAMS = {  # family: (CW folder, DP folder, G folder)
    "mt": ("mt_CW", "mt_DP", "mt_G"), "zip": ("zip_CW", "zip_DP_all", "zip_G"),
    "zip4L": ("zip4L_CW", "zip4L_DP", "zip4L_G"), "znt": ("znt_CW", "znt_DP", "znt_G"),
    "nramp": ("nramp_CW", "nramp_DP", "nramp_G"), "nramp2": ("nramp2_CW", "nramp2_DP", "nramp2_G"),
    "nramp3": ("nramp3_CW", "nramp3_DP", "nramp3_G"), "pcs": ("pcs_CW", "pcs_DP", "pcs_G"),
    "gsh": ("gsh_CW", "gsh_DP", "gsh_G"), "gclm": ("gclm_CW", "gclm_DP", "gclm_G"),
    "GST": ("GST_CW", "GST_DP", "GST_G"), "GPX": ("GPX_CW", "GPX_DP", "GPX_G"),
    "abcc": ("abcc_CW", "abcc_DP", "abcc_G"), "cu": ("cu_CW", "cu_DP", "cu_G"),
    "atp7": ("atp7_CW", "atp7_DP", "atp7_G"), "atp7B": ("atp7B_CW", "atp7_DPself", "atp7B_G"),
    "serca": ("serca_CW", "serca_DP", "serca_G"), "pmca": ("pmca_CW", "pmca_DP", "pmca_G"),
    "spca": ("spca_CW", "spca_DP", "spca_G"), "pi": ("pi_CW", "pi_DP", "pi_G"),
    "ferritin": ("ferritin_CW", "ferritin_DP", "ferritin_G"),
    "ferritinT": ("ferritinT_CW", "ferritinT_DP", "ferritinT_G"),  # tandem settings (run_ferritin_tandem.sh)
    "AOXT": ("AOXT_CW", "AOXT_DP", "AOXT_G"), "HSPT": ("HSPT_CW", "HSPT_DP", "HSPT_G"),  # run_tandem_families.sh
    **{f: (f"{f}v2_CW", f"{f}v2_DP", f"{f}v2_G") for f in ("AOX", "HSP", "METAL2", "ABCB6", "IRON", "IRON3", "FPN3")},
}
GEN = ("CW", "DP", "G")
RBH_ID, EXTRA_ID, EXTRA_COV, FRAG, TANDEM = 75, 85, 0.5, 0.6, 200_000

al = Align.PairwiseAligner(mode="local", open_gap_score=-11, extend_gap_score=-1)
al.substitution_matrix = substitution_matrices.load("BLOSUM62")
_cache = {}


def searched(folder):
    return os.path.isdir(folder)


def load(folder, tag=""):
    """models of one folder (empty if the search ran but found nothing): id -> model dict"""
    if not os.path.exists(os.path.join(folder, "models.tsv")): return {}
    seqs, name = {}, None
    for l in open(os.path.join(folder, "proteins.faa")):
        if l.startswith(">"): name = l[1:].split()[0]; seqs[name] = []
        elif name: seqs[name].append(l.strip())
    out = {}
    with open(os.path.join(folder, "models.tsv")) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            s = "".join(seqs.get(r["model_id"], [])).rstrip("*")
            out[tag + r["model_id"]] = dict(scaf=r["chrom"], chrom=re.sub(r"(\.\d+)?(_RagTag)?$", "", r["chrom"]),
                                            start=int(r["start"]), end=int(r["end"]), len=len(s), seq=s,
                                            braker=r.get("braker_gene", ""),
                                            stops=[i + 1 for i, c in enumerate(s) if c == "*"])
    return out


def aln(a, b):
    key = (a, b)
    if key not in _cache:
        x, y = a.replace("*", "X"), b.replace("*", "X")
        _cache[key] = al.align(x, y)[0] if x and y else None
    return _cache[key]


def compare(a, b):
    """(score, identity %, coverage of the shorter protein)"""
    A = aln(a, b)
    if A is None: return 0, 0, 0
    c = A.counts(); n = c.identities + c.mismatches
    return A.score, 100 * c.identities / max(n, 1), n / min(len(a), len(b))


def shared_stops(ma, mb):
    """stops of model a that fall on the aligned codon of a stop in model b"""
    if not ma["stops"] or not mb["stops"]: return 0
    A = aln(ma["seq"], mb["seq"])
    if A is None: return 0
    sb, k = set(mb["stops"]), 0
    for (s1, e1), (s2, e2) in zip(*A.aligned):
        for p in ma["stops"]:
            if s1 < p <= e1 and (p - s1 + s2) in sb: k += 1
    return k


def chrnum(c):
    m = re.search(r"OX2438(\d\d)", c)
    return f"chr{int(m.group(1)) - 10}" if m else c


def read_agp(path):
    comps = {}
    for l in open(path):
        if l.startswith("#"): continue
        f = l.rstrip("\n").split("\t")
        if len(f) > 5 and f[4] not in ("N", "U"):
            comps.setdefault(f[0], []).append((int(f[1]), int(f[2]), f[5]))
    return comps


def contigs(m, agp):
    if agp is None: return None
    hits = [c for s, e, c in agp.get(m["scaf"], []) if s <= m["end"] and e >= m["start"]]
    return hits or [m["scaf"]]  # unplaced contig = itself


def family(fam, folders, agps):
    M = {}
    for g, f in zip(GEN, folders):
        M[g] = load(f)
        extra = load(f"{fam}_{g}_unpl", "u:")
        for k, m in extra.items():  # skip unplaced models already found by the main search
            if not any(x["scaf"] == m["scaf"] and x["start"] <= m["end"] and x["end"] >= m["start"] for x in M[g].values()):
                M[g][k] = m
    ALT = {g: load(f"{fam}_{g}alt_unpl", "a:") for g in GEN}  # other haplotype (CW hap2, G purged haplotigs)
    ids = [(g, m) for g in GEN for m in M[g]]
    best = {k: {} for k in ids}  # (g, m) -> {other genome: (score, ident, cov, other id)}
    for i, (g1, m1) in enumerate(ids):
        for g2, m2 in ids[i + 1:]:
            if g1 == g2: continue
            sc, idt, cov = compare(M[g1][m1]["seq"], M[g2][m2]["seq"])
            for (ga, ma), (gb, mb) in (((g1, m1), (g2, m2)), ((g2, m2), (g1, m1))):
                cur = best[(ga, ma)].get(gb)
                if cur is None or sc > cur[0]: best[(ga, ma)][gb] = (sc, idt, cov, mb)
    parent = {k: k for k in ids}
    def find(k):
        while parent[k] != k: parent[k] = parent[parent[k]]; k = parent[k]
        return k
    def union(a, b): parent[find(a)] = find(b)
    paired = set()
    for (g, m), d in best.items():
        for g2, (sc, idt, cov, m2) in d.items():
            back = best[(g2, m2)].get(g)
            if back and back[3] == m and idt >= RBH_ID and cov >= 0.3:
                union((g, m), (g2, m2)); paired |= {(g, m), (g2, m2)}
    for k in ids:  # extra copies and fragments
        if k in paired or not best[k]: continue
        g2, (sc, idt, cov, m2) = max(best[k].items(), key=lambda kv: kv[1][0])
        if idt >= EXTRA_ID and cov >= EXTRA_COV: union(k, (g2, m2))
    groups = {}
    for k in ids: groups.setdefault(find(k), []).append(k)
    order = sorted(groups.values(), key=lambda mem: min((M[g][m]["chrom"], M[g][m]["start"]) for g, m in mem))
    gid = {k: f"{fam}-{i + 1}" for i, mem in enumerate(order) for k in mem}

    alt_of = [{} for _ in order]  # each other-haplotype model goes to the group it matches best (>= 90%, >= 50%)
    for g in GEN:
        for a, am in ALT[g].items():
            bestg = None
            for i, mem in enumerate(order):
                for gg, mm in mem:
                    sc, idt, cov = compare(M[gg][mm]["seq"], am["seq"])
                    if idt >= 90 and cov >= 0.5 and (bestg is None or sc > bestg[0]): bestg = (sc, i, idt, cov)
            if bestg: alt_of[bestg[1]].setdefault(g, []).append((a, bestg[2], bestg[3]))
    rows = []
    for i, mem in enumerate(order):
        by = {g: sorted([m for gg, m in mem if gg == g], key=lambda m: (M[g][m]["chrom"], M[g][m]["start"])) for g in GEN}
        placed = {g: [m for m in by[g] if not m.startswith("u:")] for g in GEN}
        # unplaced copies count only where a genome has no placed copy; otherwise they are listed as extras
        n = {g: len(placed[g]) or len(by[g]) for g in GEN}
        if n["CW"] == n["DP"] == n["G"]: cls = "same"
        elif n["CW"] == n["DP"]: cls = "G differs"
        elif n["G"] == n["DP"]: cls = "CW differs (G = DP)"
        elif n["G"] == n["CW"]: cls = "DP differs (G = CW)"
        else: cls = "all differ"
        flags = [f"extra copy on unplaced contig in {g}" for g in GEN if placed[g] and len(by[g]) > len(placed[g])]
        def odd(g):  # genome that differs from the others in copy number or stops: show its other haplotype too
            o = [n[x] for x in GEN if x != g]
            return n[g] != o[0] or n[g] != o[1] or any(M[g][m]["stops"] for m in by[g])
        for g in GEN:
            if ALT[g] and odd(g): flags.append(f"{g} other haplotype has {len(alt_of[i].get(g, []))}")
        allm = [M[g][m] for g, m in mem]
        if any(m["len"] < FRAG * max(x["len"] for x in allm) for m in allm): flags.append("fragment")
        for g in GEN:
            ms = [M[g][m] for m in by[g]]
            for a in range(len(ms)):
                for b in range(a + 1, len(ms)):
                    if ms[a]["chrom"] == ms[b]["chrom"] and abs(ms[a]["start"] - ms[b]["start"]) < TANDEM:
                        t = f"tandem {g} {abs(ms[a]['start'] - ms[b]['start']) / 1e3:.0f} kb"
                        ca, cb = contigs(ms[a], agps.get(g)), contigs(ms[b], agps.get(g))
                        if ca is not None: t += " same contig" if set(ca) & set(cb) else " different contigs"
                        flags.append(t)
        chroms = {g: {M[g][m]["chrom"] for m in placed[g]} for g in GEN if placed[g]}
        if len(chroms) > 1 and not set.intersection(*chroms.values()): flags.append("chrom differs")
        if len({bool(M[g][m]["stops"]) for g, m in mem}) > 1: flags.append("stops differ")
        sh = []
        for a, b in (("CW", "DP"), ("CW", "G"), ("G", "DP")):
            k = sum(shared_stops(M[a][x], M[b][y]) for x in by[a] for y in by[b])
            if k: sh.append(f"{a}-{b} share {k} stop(s)")
        if sh: flags.append("; ".join(sh))

        def desc(g):
            s = []
            for m in by[g]:
                x = M[g][m]
                t = f"{chrnum(x['chrom'])}:{x['start'] / 1e6:.3f} {x['len']}aa"
                if x["stops"]: t += f" STOP@{','.join(map(str, x['stops']))}"
                if x["braker"] not in ("", "none"): t += f" ({x['braker']})"
                c = contigs(x, agps.get(g))
                if c: t += f" [{','.join(c)}]"
                s.append(t)
            if not s:  # nearest model of this genome to any member
                cands = [(compare(M[gg][mm]["seq"], M[g][o]["seq"]), o) for gg, mm in mem for o in M[g]]
                if cands:
                    (sc, idt, cov), o = max(cands, key=lambda c: c[0][0])
                    x = M[g][o]
                    s.append(f"- (nearest: {chrnum(x['chrom'])}:{x['start'] / 1e6:.3f} {x['len']}aa"
                             f"{' STOP@' + ','.join(map(str, x['stops'])) if x['stops'] else ''}"
                             f" {idt:.0f}%/{cov:.2f} in {gid[(g, o)]})")
                else: s.append("-")
            if alt_of[i].get(g) and odd(g):
                s.append("other haplotype: " + ", ".join(f"{ALT[g][a]['scaf']}:{ALT[g][a]['start'] / 1e6:.3f} {ALT[g][a]['len']}aa"
                         + (f" STOP@{','.join(map(str, ALT[g][a]['stops']))}" if ALT[g][a]["stops"] else "")
                         + f" {idt:.0f}%/{cov:.2f}" for a, idt, cov in alt_of[i][g]))
            return "; ".join(s)

        def pid(a, b):  # identity of the best-matching pair
            v = [compare(M[a][x]["seq"], M[b][y]["seq"]) for x in by[a] for y in by[b]]
            return f"{max(v)[1]:.1f}" if v else ""
        rows.append(dict(group=f"{fam}-{i + 1}", family=fam, cls=cls, n_CW=n["CW"], n_DP=n["DP"], n_G=n["G"],
                         flags=" | ".join(flags), id_CW_DP=pid("CW", "DP"), id_CW_G=pid("CW", "G"),
                         id_G_DP=pid("G", "DP"), CW=desc("CW"), DP=desc("DP"), G=desc("G")))
    return rows, {g: len(M[g]) for g in GEN}, gid, M, ALT, alt_of, order


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("families", nargs="*")
    ap.add_argument("--agp", action="append", default=[], help="GENOME=ragtag.scaffold.agp (CW, DP or G)")
    a = ap.parse_args()
    agps = {k: read_agp(v) for k, v in (x.split("=", 1) for x in a.agp)}
    want = a.families or list(FAMS)
    os.makedirs("compare_families", exist_ok=True)
    keys = ["group", "family", "cls", "n_CW", "n_DP", "n_G", "flags", "id_CW_DP", "id_CW_G", "id_G_DP", "CW", "DP", "G"]
    summ = []
    print(f"{'family':<10}{'CW':>5}{'DP':>5}{'G':>5}   groups: same / CW differs (G=DP) / DP differs (G=CW) / G differs / all differ")
    for fam in want:
        folders = FAMS.get(fam)
        if not folders: print(f"{fam}: unknown family"); continue
        missing = [f for f in folders if not searched(f)]
        if missing: print(f"{fam:<10} skipped (not searched: {', '.join(missing)})"); continue
        rows, tot = family(fam, folders, agps)[:2]
        with open(f"compare_families/{fam}.tsv", "w") as fh:
            fh.write("\t".join(keys) + "\n")
            for r in rows: fh.write("\t".join(str(r[k]) for k in keys) + "\n")
        c = [sum(r["cls"] == k for r in rows) for k in ("same", "CW differs (G = DP)", "DP differs (G = CW)", "G differs", "all differ")]
        print(f"{fam:<10}{tot['CW']:>5}{tot['DP']:>5}{tot['G']:>5}   " + " / ".join(map(str, c)))
        summ += [r for r in rows if r["cls"] != "same" or r["flags"]]
    with open("compare_families/summary.tsv", "w") as fh:
        fh.write("\t".join(keys) + "\n")
        for r in summ: fh.write("\t".join(str(r[k]) for k in keys) + "\n")
    print(f"\n{len(summ)} groups that differ in copy number or carry a flag (compare_families/summary.tsv):\n")
    for r in summ:
        print(f"[{r['group']}] {r['cls']}  (CW {r['n_CW']}, DP {r['n_DP']}, G {r['n_G']};"
              f" identity CW-DP {r['id_CW_DP'] or '-'}, CW-G {r['id_CW_G'] or '-'}, G-DP {r['id_G_DP'] or '-'})")
        if r["flags"]: print(f"     flags: {r['flags']}")
        for g in GEN: print(f"     {g:<3} {r[g]}")


if __name__ == "__main__":
    main()
