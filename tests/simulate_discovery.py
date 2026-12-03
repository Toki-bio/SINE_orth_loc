#!/usr/bin/env python3
"""Toy for read-based discovery of new SINE insertions (docs/read_discovery.md).

simulate_discovery.py --seed 1 --cov 20 -o DIR

Writes in DIR:
  bank.fa          three SINE consensuses (D1 180 bp, D2 260 bp, D3 120 bp; each with a poly(A) tail)
  ref.fa (+ .fai written by samtools later)  two random chromosomes with old reference copies (12-20 % diverged,
                   some 5'-truncated) and one duplicated 5-kb block (segdup)
  ref-SINEs.bed    the reference copies (name = consensus)
  R1.fq, R2.fq     2x150 paired reads of a diploid individual (insert ~N(350,50)), each haplotype = the reference
                   + 0.2 % private SNPs + new insertions (heterozygous or homozygous) + some reference copies deleted
  truth.tsv        one row per new insertion: id chrom X tsd strand cons zyg case div seq (inserted sequence, ref strand)
                   (X = 0-based start of the target site in the reference; the sample carries
                   ref[:X+tsd] + SINE + ref[X:], i.e. the TSD on both sides)
  truth_deleted.tsv  reference copies removed in the sample (must not be called as new)
Cases: unique (fresh, 0.5 % diverged), div5 (5 % diverged), trunc (5'-truncated), near_ref (insertion 20-40 bp from a
reference copy), segdup (inside the duplicated block).

simulate_discovery.py --haps H1.fa H2.fa --seed 1 --cov 20 -o DIR
  only R1.fq, R2.fq: the same read model from two real haplotype sequences (cov/2 from each), e.g. the two
  haplotypes of one assembled individual; truth then comes from comparing the haplotypes (SINE_orth_loc).
"""
import argparse
import gzip
import os
import random

B = 'ACGT'


def rnd(rng, n, gc=0.42):
    w = [(1 - gc) / 2, gc / 2, gc / 2, (1 - gc) / 2]
    return ''.join(rng.choices(B, weights=w, k=n))


def mut(rng, s, r):
    return ''.join(rng.choice([b for b in B if b != c]) if rng.random() < r else c for c in s)


def rc(s):
    return s[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--cov', type=float, default=20)
    ap.add_argument('--chrom-len', type=int, default=600000)
    ap.add_argument('--ref-copies', type=int, default=150, help='old reference copies per chromosome')
    ap.add_argument('-o', '--out', required=True)
    ap.add_argument('--haps', nargs=2, metavar=('H1.fa', 'H2.fa'),
                    help='only simulate the reads, from two real haplotype FASTAs (toy genome and events skipped)')
    ap.add_argument('--gz', action='store_true', help='with --haps: write R1.fq.gz, R2.fq.gz (gzip level 1)')
    a = ap.parse_args()
    if a.haps:
        return reads_only(a)
    rng = random.Random(a.seed)
    os.makedirs(a.out, exist_ok=True)
    P = lambda f: os.path.join(a.out, f)

    bank = {'D1': rnd(rng, 180) + 'A' * 15, 'D2': rnd(rng, 260) + 'A' * 15, 'D3': rnd(rng, 120) + 'A' * 12}
    with open(P('bank.fa'), 'w') as f:
        for k, v in bank.items():
            f.write(f'>{k}\n{v}\n')

    # reference: random chromosomes, old copies placed at random non-overlapping slots
    ref, refbed = {}, []
    for c in ('chr1', 'chr2'):
        s = rnd(rng, a.chrom_len)
        slots = sorted(rng.sample(range(1000, a.chrom_len - 1000, 1000), a.ref_copies), reverse=True)
        for p in slots:                       # insert from the right so earlier positions stay valid
            cons = rng.choice(list(bank))
            cp = mut(rng, bank[cons], rng.uniform(0.12, 0.20))
            if rng.random() < 0.3:
                cp = cp[rng.randrange(20, len(cp) // 2):]
            strand = rng.choice('+-')
            if strand == '-':
                cp = rc(cp)
            s = s[:p] + cp + s[p:]
            refbed.append([c, p, p + len(cp), cons, strand])
        ref[c] = s
    # recompute copy coordinates after all insertions (insertions went right-to-left, so shift left ones)
    for c in ref:
        rows = sorted([r for r in refbed if r[0] == c], key=lambda r: r[1])
        shift = 0
        for r in rows:
            ln = r[2] - r[1]
            r[1] += shift
            r[2] = r[1] + ln
            shift += ln
    # one duplicated 5-kb block: chr1 block copied into chr2
    blk_src = 300000
    block = ref['chr1'][blk_src:blk_src + 5000]
    dst = 450000
    while any(r[0] == 'chr2' and r[1] - 500 <= dst <= r[2] + 500 for r in refbed):
        dst += 1000                           # never put the block inside or next to a reference copy
    ref['chr2'] = ref['chr2'][:dst] + block + ref['chr2'][dst:]
    for r in refbed:
        if r[0] == 'chr2' and r[1] >= dst:
            r[1] += 5000
            r[2] += 5000
    refbed.sort()
    with open(P('ref.fa'), 'w') as f:
        for c, s in ref.items():
            f.write(f'>{c}\n' + '\n'.join(s[i:i + 80] for i in range(0, len(s), 80)) + '\n')
    with open(P('ref-SINEs.bed'), 'w') as f:
        for c, s0, e0, cons, st in refbed:
            f.write(f'{c}\t{s0}\t{e0}\t{cons}\t0\t{st}\n')

    # events: positions at least 3 kb from each other and from reference copies (except near_ref)
    taken = []

    def free(c, x, d=3000):
        return all(not (cc == c and abs(x - xx) < d) for cc, xx in taken)

    def near_copy(c, x, d):
        return any(r[0] == c and r[1] - d - 300 <= x <= r[2] + d + 300 for r in refbed)

    events = []
    plan = [('unique', 0.005, 24), ('div5', 0.05, 12), ('trunc', 0.005, 8), ('near_ref', 0.005, 8), ('segdup', 0.005, 3)]
    n = 0
    for case, div, cnt in plan:
        for _ in range(cnt):
            for _try in range(10000):
                if case == 'near_ref':
                    r = rng.choice(refbed)
                    c = r[0]
                    x = r[2] + rng.randint(20, 40) if rng.random() < 0.5 else r[1] - rng.randint(20, 40)
                    ok = free(c, x)
                elif case == 'segdup':
                    c, x = 'chr1', blk_src + rng.randint(500, 4500)
                    ok = free(c, x, 1000)
                else:
                    c = rng.choice(list(ref))
                    x = rng.randrange(2000, len(ref[c]) - 2000)
                    ok = free(c, x) and not near_copy(c, x, 0)
                if ok:
                    break
            taken.append((c, x))
            cons = rng.choice(list(bank))
            seq = mut(rng, bank[cons], div)
            if case == 'trunc':
                seq = seq[rng.randrange(30, 80):]
            seq = seq + 'A' * rng.randint(0, 10)      # poly(A) length varies
            strand = rng.choice('+-')
            n += 1
            events.append(dict(id=f'new{n:03d}', chrom=c, x=x, tsd=rng.randint(8, 16), strand=strand, cons=cons,
                               zyg=rng.choice(['het', 'hom']), case=case, div=div,
                               seq=seq if strand == '+' else rc(seq)))
    # reference copies deleted in the sample (homozygous), away from events
    dels = []
    for r in rng.sample(refbed, 40):
        if len(dels) == 5:
            break
        if free(r[0], r[1]) and r[0] == 'chr2' and r[1] < 440000:
            taken.append((r[0], r[1]))
            dels.append(r)

    with open(P('truth.tsv'), 'w') as f:
        f.write('id\tchrom\tX\ttsd\tstrand\tcons\tzyg\tcase\tdiv\tseq\n')
        for e in events:
            f.write(f"{e['id']}\t{e['chrom']}\t{e['x']}\t{e['tsd']}\t{e['strand']}\t{e['cons']}\t{e['zyg']}\t{e['case']}\t{e['div']}\t{e['seq']}\n")
    with open(P('truth_deleted.tsv'), 'w') as f:
        f.write('chrom\tstart\tend\tcons\tstrand\n')
        for r in dels:
            f.write('\t'.join(map(str, r)) + '\n')

    # two haplotypes; apply edits right-to-left per chromosome
    haps = []
    for h in range(2):
        hs = {}
        for c, s in ref.items():
            edits = []
            for e in events:
                if e['chrom'] == c and (e['zyg'] == 'hom' or h == 0):
                    edits.append((e['x'], 'ins', e))
            for r in dels:
                if r[0] == c:
                    edits.append((r[1], 'del', r))
            s2 = mut(rng, s, 0.002)
            for pos, kind, obj in sorted(edits, key=lambda t: t[0], reverse=True):
                if kind == 'ins':
                    x, t = obj['x'], obj['tsd']
                    s2 = s2[:x + t] + obj['seq'] + s2[x:]
                else:
                    s2 = s2[:obj[1]] + s2[obj[2]:]
            hs[c] = s2
        haps.append(hs)

    k = write_reads(rng, haps, a.cov, P)
    print(f'{len(events)} new insertions, {len(dels)} deleted reference copies, {len(refbed)} reference copies, {k} pairs')


def write_reads(rng, haps, cov, P, gz=False):
    """2x150 pairs, insert ~N(350,50) (min 200), 0.3 % substitutions; cov/2 per haplotype -> P('R1.fq'), P('R2.fq')
    (gz: R1.fq.gz, R2.fq.gz, gzip level 1; same reads)."""
    k = 0
    if gz:
        op = lambda f: gzip.open(P(f + '.gz'), 'wt', compresslevel=1)
    else:
        op = lambda f: open(P(f), 'w')
    with op('R1.fq') as f1, op('R2.fq') as f2:
        for h, hs in enumerate(haps):
            for c, s in hs.items():
                nfrag = int(cov / 2 * len(s) / 300)
                for _ in range(nfrag):
                    L = max(200, int(rng.gauss(350, 50)))
                    p = rng.randrange(0, len(s) - L)
                    frag = s[p:p + L]
                    if rng.random() < 0.5:
                        frag = rc(frag)
                    r1, r2 = frag[:150], rc(frag[-150:])
                    r1 = ''.join(rng.choice([b for b in B if b != ch]) if rng.random() < 0.003 else ch for ch in r1)
                    r2 = ''.join(rng.choice([b for b in B if b != ch]) if rng.random() < 0.003 else ch for ch in r2)
                    k += 1
                    f1.write(f'@f{k}_h{h}_{c}_{p}/1\n{r1}\n+\n{"I" * 150}\n')
                    f2.write(f'@f{k}_h{h}_{c}_{p}/2\n{r2}\n+\n{"I" * 150}\n')
    return k


def read_fasta(path):
    seqs, name, buf = {}, None, []
    with open(path, encoding='utf-8') as f:
        for line in f:
            line = line.rstrip('\r\n')
            if line.startswith('>'):
                if name is not None:
                    seqs[name] = ''.join(buf).upper()
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line)
    if name is not None:
        seqs[name] = ''.join(buf).upper()
    return seqs


def reads_only(a):
    """--haps H1.fa H2.fa: the toy's reads from two real haplotype sequences (no toy genome, no planted events)."""
    rng = random.Random(a.seed)
    os.makedirs(a.out, exist_ok=True)
    haps = [read_fasta(f) for f in a.haps]
    k = write_reads(rng, haps, a.cov, lambda f: os.path.join(a.out, f), gz=a.gz)
    sizes = ', '.join(f'{c} {len(s)}' for hs in haps for c, s in hs.items())
    print(f'reads from {a.haps[0]} + {a.haps[1]} ({sizes}), cov {a.cov} ({a.cov / 2} per haplotype): {k} pairs')


if __name__ == '__main__':
    main()
