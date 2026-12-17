#!/usr/bin/env python3
"""Farm22: write +-14 kb assembly windows around every FAM10 block anchor (fam10_blocks_by_end.tsv) as FASTA to stdout.
Usage: python3 junction_homeology_fetch.py genomes21.tsv fam10_blocks_by_end.tsv | gzip > inputs/fam10_block_windows.fa.gz
Header: >isolate|contig|anchor_pos|strand|window_start0|window_end0 (contig orientation)."""
import sys, os, csv
g={}
for r in csv.DictReader(open(sys.argv[1]), delimiter='\t'): g[r['isolate']]=r['genome_fa']
rows=list(csv.DictReader(open(sys.argv[2]), delimiter='\t'))
W=14000
need={}
for r in rows:
    if r['isolate']=='CEW1': continue
    need.setdefault(r['isolate'],[]).append(r)
def fai(path):
    d={}
    if os.path.exists(path+'.fai'):
        for l in open(path+'.fai'):
            f=l.split('\t'); d[f[0]]=(int(f[1]),int(f[2]),int(f[3]),int(f[4]))
    return d
for iso,rs in need.items():
    fa=g[iso]; idx=fai(fa)
    if not idx:
        sys.stderr.write('nofai '+fa+'\n'); continue
    fh=open(fa,'rb')
    for r in rs:
        ctg=r['contig']; key=ctg if ctg in idx else next(k for k in idx if k.split('|')[-1]==ctg); L,off,lb,lw=idx[key]
        a=max(0,int(r['anchor_pos'])-W); b=min(L,int(r['anchor_pos'])+W)
        def get(p):
            return off + (p//lb)*lw + p%lb
        fh.seek(get(a)); raw=fh.read(get(b)-get(a)+lw).decode().replace('\n','')[:b-a]
        print(f">{iso}|{ctg}|{r['anchor_pos']}|{r['strand']}|{a}|{b}\n{raw}")
