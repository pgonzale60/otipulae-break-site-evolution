#!/usr/bin/env python3
"""6a J4b: apply reviewed edits to the reference and write the patched FASTA plus MANIFEST.yaml.

Usage: cew1_6a_patch_ref.py REF_IN EDITS_TSV CANDIDATES_TSV OUT_FA OUT_MANIFEST

EDITS_TSV columns (tab, header): contig, pos, ref, alt, site, note[, check]. Positions are 1-based in REF_IN and VCF-style
(an indel's ref/alt both start with the anchor base). Every ref allele is checked against REF_IN. For each edited
site the patched window must equal the ONT alt window in CANDIDATES_TSV (ungapped), else the script stops. A site whose
check column is CONS_FA:START:END (ONT read consensus over ref START..END) is instead checked by edit distance
<= MAX_CONS_DIST between the patched region and that consensus, since the consensus carries ONT indel noise.
A check of - (small indels from the Clair3 triage) verifies only the reference allele.
REF_IN is never modified; OUT_FA must not exist.
"""
import hashlib
import os
import sys

MAX_CONS_DIST = 15


def load_fasta(path):
    seqs, order, name, buf = {}, [], None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(buf)
                name = line[1:].split()[0]
                order.append(name)
                buf = []
            else:
                buf.append(line.strip())
    if name:
        seqs[name] = "".join(buf)
    return seqs, order


def apply(seq, edits, offset=1):
    """Apply (pos, ref, alt) edits right to left; offset is the 1-based position of seq[0]."""
    for pos, ref, alt in sorted(edits, reverse=True):
        i = pos - offset
        if seq[i:i + len(ref)].upper() != ref:
            raise SystemExit(f"ref allele mismatch at {pos}: expected {ref}, found {seq[i:i + len(ref)]}")
        seq = seq[:i] + alt + seq[i + len(ref):]
    return seq


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def show(allele):
    return allele if len(allele) <= 40 else f"{allele[:20]}...{allele[-20:]}({len(allele)}bp,md5:{hashlib.md5(allele.encode()).hexdigest()[:8]})"


def edit_distance(a, b):
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[j - 1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]


def main():
    ref_in, edits_tsv, cand_tsv, out_fa, out_manifest = sys.argv[1:6]
    if os.path.exists(out_fa):
        raise SystemExit(f"{out_fa} exists; refusing to overwrite")
    seqs, order = load_fasta(ref_in)

    edits = []
    with open(edits_tsv) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            c, pos, ref, alt, site, note = f[:6]
            edits.append((c, int(pos), ref, alt, int(site), note, f[6] if len(f) > 6 else ""))

    cands = {}
    with open(cand_tsv) as fh:
        header = next(fh).rstrip("\n").split("\t")
        for line in fh:
            row = dict(zip(header, line.rstrip("\n").split("\t")))
            cands[(row["contig"], int(row["site"]))] = row

    for c, site in sorted({(e[0], e[4]) for e in edits}):
        group = [(p, r, a) for cc, p, r, a, s, _, _ in edits if cc == c and s == site]
        check = next(e[6] for e in edits if e[0] == c and e[4] == site)
        if check == "-":  # small indel from the Clair3 triage: only the reference allele is checked here
            for p, r, _ in group:
                if seqs[c][p - 1:p - 1 + len(r)].upper() != r:
                    raise SystemExit(f"ref allele mismatch at {c}:{p}")
        elif check:
            cons_fa, a0, b0 = check.split(":")
            a0, b0 = int(a0), int(b0)
            patched = apply(seqs[c][a0 - 1:b0], group, a0)
            cons = "".join(l.strip() for l in open(cons_fa) if l[0] != ">").upper()
            d = edit_distance(patched, cons)
            if d > MAX_CONS_DIST:
                raise SystemExit(f"{c}:{site} patched region differs from ONT consensus by {d} edits")
        else:
            row = cands[(c, site)]
            ws, ref_w = int(row["ref_window_start"]), row["ref_window"]
            patched = apply(ref_w, group, ws)
            if patched != row["ont_alt_window"]:
                raise SystemExit(f"{c}:{site} patched window {patched} != ONT alt window {row['ont_alt_window']}")

    for c in {e[0] for e in edits}:
        seqs[c] = apply(seqs[c], [(p, r, a) for cc, p, r, a, _, _, _ in edits if cc == c])

    with open(out_fa, "w") as fh:
        for name in order:
            fh.write(f">{name}\n")
            s = seqs[name]
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")

    with open(out_manifest, "w") as fh:
        fh.write("reference: nxOscTipu1.2\n")
        fh.write(f"derived_from: {os.path.basename(ref_in)}\n")
        fh.write(f"derived_from_md5: {md5(ref_in)}\n")
        fh.write(f"patched_md5: {md5(out_fa)}\n")
        fh.write("coordinates: positions below are nxOscTipu1.1; downstream of an indel shift by the net length change\n")
        fh.write("edits:\n")
        for c, p, r, a, site, note, _ in sorted(edits):
            fh.write(f"  - {{contig: {c}, pos: {p}, ref: {show(r)}, alt: {show(a)}, site: {site}, "
                     f"net_bp: {len(a) - len(r)}, evidence: \"{note}\"}}\n")


if __name__ == "__main__":
    main()
