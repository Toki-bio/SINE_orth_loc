#!/usr/bin/env python3
"""Check of simulate_discovery.py output: for every planted insertion, count the reads (either mate, either strand)
that carry its exact left junction (20 bp reference flank ending at X+tsd + first 20 bp of the inserted sequence) and
its right junction (last 20 bp of the insert + 20 bp of reference from X). Also check every reference copy in
ref-SINEs.bed lies inside its chromosome. Usage: check_discovery_toy.py DIR"""
import sys
import os


def rc(s):
    return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        if line.startswith('>'):
            name = line[1:].split()[0]
            seqs[name] = []
        else:
            seqs[name].append(line.strip())
    return {k: ''.join(v) for k, v in seqs.items()}


d = sys.argv[1]
ref = read_fasta(os.path.join(d, 'ref.fa'))
bad = sum(1 for l in open(os.path.join(d, 'ref-SINEs.bed')) if int(l.split()[2]) > len(ref[l.split()[0]]))
print(f'reference copies outside their chromosome: {bad}')
rows = [l.rstrip('\n').split('\t') for l in open(os.path.join(d, 'truth.tsv'))][1:]
keys = {}
for r in rows:
    c, x, t, seq = r[1], int(r[2]), int(r[3]), r[9]
    left = ref[c][x + t - 20:x + t] + seq[:20]
    right = seq[-20:] + ref[c][x:x + 20]
    for side, k in (('L', left), ('R', right)):
        keys[k] = (r[0], side)
        keys[rc(k)] = (r[0], side)
cnt = {}
for fq in ('R1.fq', 'R2.fq'):
    with open(os.path.join(d, fq)) as fh:
        for i, line in enumerate(fh):
            if i % 4 != 1:
                continue
            s = line.strip()
            for j in range(0, len(s) - 39):
                h = keys.get(s[j:j + 40])
                if h:
                    cnt[h] = cnt.get(h, 0) + 1
print('id\tcase\tzyg\tL_reads\tR_reads')
for r in rows:
    print(f"{r[0]}\t{r[7]}\t{r[6]}\t{cnt.get((r[0], 'L'), 0)}\t{cnt.get((r[0], 'R'), 0)}")
