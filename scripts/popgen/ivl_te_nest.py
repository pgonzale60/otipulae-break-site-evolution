#!/usr/bin/env python3
"""#98: presence of the CEW1 IV-L Helitron/RTE nest at the IV-L end of each germline genome.

Reads the tile PAFs written by ivl_te_nest.lsf.sh (1-kb tiles of CEW1 IV:36,001-62,000, nxOscTipu1.2) and the
Earl Grey annotation of nxOscTipu1.1, and classes each genome:

  anchor   tiles starting at 57,001-61,001 (inward of the nest, single-copy in CEW1); their primary MAPQ>=20 hits
           give the IV-L contig, its orientation and the anchor position p (where IV:57,001 lands).
  nest     tiles starting at 41,001-55,001 (inside IV:40,109-56,866); a tile counts if its primary hit lies on the
           anchor contig within WINDOW bp telomere-ward of p (secondary hits are not counted: the Helitron has
           internal and genome-wide paralogs).
  marker   the retained flank IV:39,810-40,100 (between IV-L.1 and the nest), else the IV:39,001-40,000 tile, at
           MAPQ >= 20 on the anchor contig within WINDOW bp telomere-ward of p; gap = its distance to p.

  telomere if no marker maps, the contig end telomere-ward of p counts as the marker when it lies within
           WINDOW bp and its terminal 1 kb holds >= TEL_MIN telomere hexamers (contig_ends.tsv from the LSF job).

  present  nest tiles >= 12 of 15;  partial  2-11;  absent  <= 1 and marker gap < 16,000 bp (no space for the
  16.8-kb nest);  unresolved  otherwise (no anchor, or a contig that stops before any marker).

Usage: ivl_te_nest.py PAF_DIR EARLGREY_GFF3_GZ OUT_DIR
"""
import collections
import gzip
import pathlib
import sys

WINDOW = 25_000
NEST = (40_109, 56_866)  # nxOscTipu1.1, Earl Grey RND-1_FAMILY-80 start to RND-1_FAMILY-138 end
NEST_TILES = range(41_001, 56_001, 1000)  # 15 tiles fully inside the nest
ANCHOR_TILES = range(57_001, 62_000, 1000)
PRE_TILES = (39_810, 39_001)  # retained flank first, then the 1-kb tile
TEL_MIN = 50


def tile_start(name):
    return int(name.split("_")[1])


def read_paf(path):
    rows = []
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        rows.append(dict(q=tile_start(f[0]), strand=f[4], t=f[5], tlen=int(f[6]), ts=int(f[7]), te=int(f[8]),
                         mapq=int(f[11]), primary="tp:A:P" in line))
    return rows


def classify(rows, ends):
    anchors = [r for r in rows if r["q"] in ANCHOR_TILES and r["primary"] and r["mapq"] >= 20]
    if not anchors:
        return dict(contig="NA", strand="NA", anchor_pos="NA", nest_tiles=0, marker="NA", marker_gap="NA",
                    status="unresolved")
    contig, strand = collections.Counter((r["t"], r["strand"]) for r in anchors).most_common(1)[0][0]
    first = min((r for r in anchors if r["t"] == contig and r["strand"] == strand), key=lambda r: r["q"])
    # telomere-ward is lower target coordinates on + and higher on -
    p = first["ts"] if strand == "+" else first["te"]
    tlen = first["tlen"]

    def outward(r):
        mid = (r["ts"] + r["te"]) // 2
        d = p - mid if strand == "+" else mid - p
        return d if 0 < d <= WINDOW else None

    on = [r for r in rows if r["t"] == contig]
    nest = {r["q"] for r in on if r["q"] in NEST_TILES and r["primary"] and outward(r) is not None}
    marker, gap = None, None
    for q in PRE_TILES:
        d = [outward(r) for r in on if r["q"] == q and r["mapq"] >= 20 and outward(r) is not None]
        if d:
            marker, gap = q, min(d)
            break
    if marker is None and contig in ends:
        head, tail = ends[contig]
        d_end, tel = (p, head) if strand == "+" else (tlen - p, tail)
        if d_end <= WINDOW and tel >= TEL_MIN:
            marker, gap = "telomere", d_end
    n = len(nest)
    if n >= 12:
        status = "present"
    elif n >= 2:
        status = "partial"
    elif gap is not None and gap < 16_000:
        status = "absent"
    else:
        status = "unresolved"
    return dict(contig=contig, strand=strand, anchor_pos=p, nest_tiles=n, marker=marker or "NA",
                marker_gap="NA" if gap is None else gap, status=status)


def main(paf_dir, gff, out):
    out = pathlib.Path(out)
    out.mkdir(parents=True, exist_ok=True)
    with gzip.open(gff, "rt") as fh, open(out / "nest_annotation.tsv", "w") as o:
        o.write("chrom\tstart\tend\tstrand\tclass\tfamily\tconsensus_start\tconsensus_end\tkimura80\n")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[0] != "IV" or int(f[4]) < 39_500 or int(f[3]) > 57_500:
                continue
            a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            o.write("\t".join([f[0], f[3], f[4], f[6], f[2], a.get("ID", "NA"), a.get("TSTART", "NA"),
                               a.get("TEND", "NA"), a.get("KIMURA80", "NA")]) + "\n")
    cols = ["isolate", "contig", "strand", "anchor_pos", "nest_tiles", "marker", "marker_gap", "status"]
    tally = collections.Counter()
    with open(out / "nest_presence.tsv", "w") as o:
        o.write("\t".join(cols) + "\n")
        for paf in sorted(pathlib.Path(paf_dir).glob("*.tiles.paf")):
            iso = paf.name[: -len(".tiles.paf")]
            ends = {}
            ce = paf.with_name(iso + ".contig_ends.tsv")
            if ce.exists():
                for line in open(ce):
                    f = line.rstrip("\n").split("\t")
                    ends[f[0]] = (int(f[2]), int(f[3]))
            r = classify(read_paf(paf), ends)
            r["isolate"] = iso
            o.write("\t".join(str(r[c]) for c in cols) + "\n")
            if iso != "CEW1":
                tally[r["status"]] += 1
    print(dict(tally))


if __name__ == "__main__":
    main(*sys.argv[1:])
