"""PTM site localization against the Marx et al. 2013 synthetic phosphopeptides
(Nature Biotechnology, PRIDE PXD000138, run HCD_4).

  marx.py TUFFOLD PROJECT.tuff PHOSPHORS.csv [--cuts 75 90 95 99]

TUFFOLD is the `tuffold` binary, PROJECT.tuff a validated project made by
searching HCD_4's MGF against a FASTA of the library's peptides with phospho
S/T/Y variable (see AGENTS.md for the exact commands), PHOSPHORS.csv the
authors' Proteome Discoverer export (`phosphoRS_HCD_4.csv`: Mascot plus
phosphoRS on the same spectra). The script runs `tuffold localize` once per
cut (it only reads the project) and reads the TSV it exports.

Ground truth. The files list no per-peptide truth, so it is the library's
design, read off the files: every one of the 10,465 PSMs the authors matched
to the 10-residue pool `LLLD???ETK` has S, T or Y at residue 6, and the
other residues are free (the library is X-[STY]-X in the middle of a fixed
frame), so the one phosphosite of each synthetic peptide is residue 6. T9 is
part of the frame and is never the site. This is an inference from the
design, not a column; the authors' own site calls (Mascot, phosphoRS) are
never used as truth. Build the FASTA from the design too (all 20 x 3 x 20
= 1,200 sequences) so no identification of the authors picks the database.

Populations (all rank-1 PSMs passing Tuffold's PSM FDR that carry exactly one
phospho; PSMs with none, or two, cannot be a singly phosphorylated library
peptide and are counted apart):
  all    every such PSM
  agree  those whose spectrum the authors' search also gave a High-confidence
         rank-1 hit with the same sequence (the peptide is then not in doubt)
and, for the phosphoRS comparison, the PSMs of `agree` for which the CSV has
a phosphoRS row of that sequence with probabilities (same spectra, same
cuts). A PSM is localized at a cut when the probability of its called site
(the best isoform's phospho) is >= the cut; it is wrong when that site is not
residue 6. Wrong sites are split into neighbours of residue 6 (5 or 7) and
the rest. Two units are tabulated. PSM-level: one call per PSM (the best
isoform's site), true FLR = wrong calls / calls. Site-level, which is the unit
of Tuffold's decoy-Ala estimate: every candidate phospho site of every PSM with
probability >= the cut, wrong when it is not residue 6 (oxidation sites are
not scored; Tuffold's own count includes them, 63 of 3,720 sites in the run
documented in AGENTS.md). The estimate printed beside the true FLR is
Tuffold's, from `tuffold localize --site-prob`, and belongs to the site-level
rows. Wilson 95% intervals.
"""
import argparse
import csv
import math
import os
import re
import subprocess
import sys
import tempfile

SITE = 6  # 1-based residue of the true phosphosite in LLLD???ETK
MOD = re.compile(r"\[\+79\.9663\]")


def wilson(k, n, z=1.96):
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    d = 1 + z * z / n
    c = p + z * z / (2 * n)
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return (max(0.0, (c - h) / d), min(1.0, (c + h) / d))


def fmt(k, n):
    if n == 0:
        return "-"
    lo, hi = wilson(k, n)
    return f"{k}/{n} = {100 * k / n:.2f}% ({100 * lo:.1f}-{100 * hi:.1f})"


def called_sites(localized):
    """1-based residue positions carrying the phospho mark, and the bare sequence."""
    sites, pos, seq, i = [], 0, "", 0
    while i < len(localized):
        if localized[i] == "[":
            j = localized.index("]", i)
            if localized[i:j + 1] == "[+79.9663]":
                sites.append(pos)
            i = j + 1
        else:
            seq += localized[i]
            pos += 1
            i += 1
    return sites, seq


def phospho_probs(site_probabilities):
    """{residue: probability} of the phospho sites in 'T6: 90.6%, T9: 9.4%' (Tuffold
    writes 'S6(Phospho): 80.9%' once another modification is ambiguous too; oxidation
    sites are left out)."""
    out = {}
    for part in site_probabilities.split(","):
        m = re.match(r"\s*[A-Z](\d+)(?:\(([^)]*)\))?:\s*([\d.]+)%", part)
        if m and m.group(2) in (None, "Phospho"):
            out[int(m.group(1))] = float(m.group(3)) / 100
    return out


def read_tuffold(path):
    """scan -> (sequence, called phospho residue or None, its probability, {residue: probability},
    number of phospho on the best isoform) for every row of the export."""
    out, frame = {}, 0
    for r in csv.DictReader(open(path), delimiter="\t"):
        sites, seq = called_sites(r["localized_peptide"])
        if not re.fullmatch(r"LLLD...ETK", seq):
            frame += 1
            continue
        probs = phospho_probs(r["site_probabilities"])
        called = sites[0] if len(sites) == 1 else None
        scan = int(r["spectrum"].split("=")[1])
        out[scan] = (seq, called, probs.get(called), probs, len(sites))
    return out, frame


def read_authors(path):
    """scan -> list of (sequence, rank, confidence, phosphoRS {site: prob}, n_phospho)."""
    by_scan = {}
    for r in csv.DictReader(open(path, encoding="utf-8-sig")):
        probs = {}
        for part in r["phosphoRS Site Probabilities"].split(";"):
            m = re.match(r"\s*[STY]\((\d+)\):\s*([\d.]+)", part)
            if m:
                probs[int(m.group(1))] = float(m.group(2)) / 100
        n_phos = len(re.findall(r"\(Phospho\)", r["Modifications"]))
        by_scan.setdefault(int(r["First Scan"]), []).append(
            (r["Sequence"].upper(), r["Rank"], r["Confidence Level"], probs, n_phos))
    return by_scan


def table(title, rows, cuts, est=None):
    """rows: (site, probability) pairs, one per call (PSM-level) or per candidate site
    (site-level; then `est` is given and the true column counts every passing site)."""
    print(f"\n{title}  (n = {len(rows)})")
    print(f"  {'cut':>4}  {'passing':>7}  {'wrong':>5}  {'true FLR (95% CI)':<28}{'est. FLR':>9}  "
          f"{'wrong: neighbour 5/7':>20}  other")
    for c in cuts:
        kept = [(s, p) for s, p in rows if p >= c / 100 - 1e-9]
        wrong = [s for s, _ in kept if s != SITE]
        nb = sum(1 for s in wrong if abs(s - SITE) == 1)
        e = "" if est is None or est.get(c) is None else f"{est[c]:.2f}%"
        print(f"  {c:>3}%  {len(kept):>7}  {len(wrong):>5}  {fmt(len(wrong), len(kept)):<28}{e:>9}  "
              f"{nb:>20}  {len(wrong) - nb}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tuffold")
    ap.add_argument("project")
    ap.add_argument("csv")
    ap.add_argument("--cuts", type=int, nargs="+", default=[75, 90, 95, 99])
    a = ap.parse_args()

    est, tsv = {}, None
    with tempfile.TemporaryDirectory() as tmp:
        for c in a.cuts:
            out = os.path.join(tmp, f"loc{c}.tsv")
            res = subprocess.run([a.tuffold, "localize", a.project, "--site-prob", f"{c}%", "--export", out],
                                 capture_output=True, text=True, check=True)
            m = re.search(r"PTM localization: (\d+) of (\d+) ambiguous passing PSMs.*?estimated FLR ([\d.]+)%",
                          res.stdout + res.stderr)
            est[c] = float(m.group(3)) if m else None
            print(f"tuffold localize --site-prob {c}%: " + (m.group(0) if m else "no estimate (no decoy summary)"))
            if tsv is None:
                tsv = read_tuffold(out)
    tuff, frame = tsv
    authors = read_authors(a.csv)
    frame_rows = [r[0] for rows in authors.values() for r in rows if re.fullmatch(r"LLLD...ETK", r[0])]
    print(f"\ndesign check: the authors' CSV holds {len(frame_rows)} PSMs of {len(set(frame_rows))} distinct "
          f"LLLD???ETK sequences; residue 6 is S/T/Y in {sum(1 for q in frame_rows if q[5] in 'STY')} of them "
          f"(of 1,200 designed sequences, {1200 - len(set(frame_rows))} never matched)")
    single = {k: v for k, v in tuff.items() if v[4] == 1 and v[2] is not None}
    print(f"\nTuffold PSMs in the export: {len(tuff)} in the LLLD???ETK frame (+{frame} outside it, dropped); "
          f"{len(single)} with exactly one phospho; {sum(1 for v in tuff.values() if v[4] == 0)} with none "
          f"and {sum(1 for v in tuff.values() if v[4] > 1)} with several, set aside from the PSM-level tables")

    def calls(d):
        return [(v[1], v[2]) for v in d.values()]

    def sites(d):
        return [(s, p) for v in d.values() for s, p in v[3].items()]

    table("ALL, PSM level: best isoform's site of every singly phosphorylated PSM", calls(single), a.cuts)
    print(f"  best isoform is the true site in {fmt(sum(1 for v in single.values() if v[1] == SITE), len(single))}")
    table("ALL, site level: every phospho candidate site of every exported PSM", sites(tuff), a.cuts, est)
    table("ALL, site level, singly phosphorylated PSMs only", sites(single), a.cuts, est)
    for c in a.cuts:
        multi = sum(1 for v in tuff.values() if v[4] > 1 for s, p in v[3].items() if p >= c / 100 - 1e-9 and s != SITE)
        print(f"  wrong sites >= {c}% on PSMs whose best isoform carries several phospho: {multi}")

    agree, both = {}, []
    for scan, v in tuff.items():
        hits = authors.get(scan, [])
        if not any(sq == v[0] and rk == "1" and cf == "High" for sq, rk, cf, _, _ in hits):
            continue
        agree[scan] = v
        for sq, rk, cf, probs, n in hits:
            if sq == v[0] and n == 1 and probs and v[4] == 1 and v[2] is not None:
                both.append((scan, v, probs))
                break
    one = {k: v for k, v in agree.items() if v[4] == 1 and v[2] is not None}
    table("AGREE (authors' rank-1 High hit has Tuffold's sequence), PSM level", calls(one), a.cuts)
    print(f"  best isoform is the true site in {fmt(sum(1 for v in one.values() if v[1] == SITE), len(one))}")
    table("AGREE, site level", sites(agree), a.cuts, est)

    print(f"\nSame {len(both)} spectra for both tools (one phospho; the CSV has a phosphoRS row of Tuffold's sequence)")
    table("  Tuffold, PSM level", [(v[1], v[2]) for _, v, _ in both], a.cuts)
    table("  phosphoRS, PSM level", [(max(p, key=p.get), max(p.values())) for _, _, p in both], a.cuts)
    table("  Tuffold, site level", [(s, q) for _, v, _ in both for s, q in v[3].items()], a.cuts)
    table("  phosphoRS, site level", [(s, q) for _, _, p in both for s, q in p.items()], a.cuts)
    same = sum(1 for _, v, p in both if v[1] == max(p, key=p.get))
    print(f"\nthe two name the same site on {fmt(same, len(both))}")
    shared = [(scan, v[1]) for scan, v, p in both if v[1] == max(p, key=p.get) and v[1] != SITE]
    print(f"both name the same site other than residue 6 on {len(shared)} spectra "
          f"(each is a wrong call by the design truth, or a flaw in it): {shared}")


if __name__ == "__main__":
    sys.exit(main())
