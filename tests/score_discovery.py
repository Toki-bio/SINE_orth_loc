#!/usr/bin/env python3
"""Score insertion calls against simulate_discovery.py truth.

score_discovery.py --truth DIR/truth.tsv --deleted DIR/truth_deleted.tsv --calls FILE --format temp2|melt [--tol 30]

A call matches a planted insertion on the same chromosome when its start lies within --tol bp of the target site X.
Reports per case: planted, found, exact TSD (call start == X and end == X+tsd), right consensus, right strand,
frequency/genotype vs zygosity; then every unmatched call (false call) with what lies there (deleted reference copy,
reference copy within 300 bp, nothing). A second call within --tol of a matched truth site is listed as DUPLICATE,
not as a false call. MELT POS is taken as the 0-based insertion point (VCF POS = the base before the insertion).
"""
import argparse
import collections


def load_calls(path, fmt):
    calls = []
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.rstrip('\n').split('\t')
        if fmt == 'temp2':
            # col 4 lists every subfamily with > half of the top support, comma-separated, in no fixed order
            # (removeRedundantIns.sh), so a call names a set of consensuses, not one
            names = [x.split(':')[0] for x in f[3].split(',')]
            calls.append(dict(chrom=f[0], start=int(f[1]), end=int(f[2]), cons=names, strand=f[5],
                              freq=f[4], kind=f[6], support=f[7], raw=line.rstrip('\n')))
        elif fmt == 'melt':                   # VCF: CHROM POS ID REF ALT QUAL FILTER INFO FORMAT sample
            info = dict(kv.split('=', 1) if '=' in kv else (kv, '') for kv in f[7].split(';'))
            mei = info.get('MEINFO', '?,?,?,?').split(',')
            tsd = info.get('TSD', '')
            # VCF POS of an insertion = 1-based base before it, so the 0-based insertion point is POS itself
            # (matches TEMP2's 0-based start; on the hapctl control MELT POS == truth X at 24 found sites)
            pos = int(f[1])
            gt = f[9].split(':')[0] if len(f) > 9 else '?'
            calls.append(dict(chrom=f[0], start=pos, end=pos + (len(tsd) if tsd not in ('', 'null') else 0),
                              # ALLCONS (added when merging per-consensus MELT VCFs at one site) lists every
                              # consensus called there, like TEMP2 col 4; otherwise MEINFO's single name
                              cons=info['ALLCONS'].split('|') if 'ALLCONS' in info else [mei[0]], strand=mei[3] if len(mei) > 3 else '?', freq=gt, kind=f[6],
                              support=info.get('SR', '?'), raw='\t'.join(f[:8])[:200]))
    return calls


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--truth', required=True)
    ap.add_argument('--deleted', required=True)
    ap.add_argument('--refbed', required=True)
    ap.add_argument('--calls', required=True)
    ap.add_argument('--format', choices=('temp2', 'melt'), required=True)
    ap.add_argument('--tol', type=int, default=30)
    a = ap.parse_args()
    truth = [dict(zip(['id', 'chrom', 'X', 'tsd', 'strand', 'cons', 'zyg', 'case', 'div'], l.rstrip('\n').split('\t')[:9]))
             for l in list(open(a.truth))[1:]]
    for t in truth:
        t['X'], t['tsd'] = int(t['X']), int(t['tsd'])
    dels = [l.rstrip('\n').split('\t') for l in list(open(a.deleted))[1:]]
    refs = [l.split('\t')[:3] for l in open(a.refbed)]
    calls = load_calls(a.calls, a.format)
    used = set()
    stat = collections.defaultdict(collections.Counter)
    print('id\tcase\tzyg\tfound\tcall_start-end\texact_TSD\tcons_ok\tstrand_ok\tfreq_or_GT\ttype\tsupport\tcall_cons\tdist')
    for t in truth:
        best = None
        for i, c in enumerate(calls):
            if c['chrom'] == t['chrom'] and abs(c['start'] - t['X']) <= a.tol:
                if best is None or abs(c['start'] - t['X']) < abs(calls[best]['start'] - t['X']):
                    best = i
        s = stat[t['case']]
        s['planted'] += 1
        if best is None:
            print(f"{t['id']}\t{t['case']}\t{t['zyg']}\tno")
            continue
        used.add(best)
        c = calls[best]
        exact = c['start'] == t['X'] and c['end'] == t['X'] + t['tsd']
        cons_ok = t['cons'] in c['cons']
        s['found'] += 1
        s['exact_TSD'] += exact
        s['cons_ok'] += cons_ok
        s['strand_ok'] += c['strand'] == t['strand']
        print(f"{t['id']}\t{t['case']}\t{t['zyg']}\tyes\t{c['start']}-{c['end']}\t{exact}\t{cons_ok}\t"
              f"{c['strand'] == t['strand']}\t{c['freq']}\t{c['kind']}\t{c['support']}\t{','.join(c['cons'])}\t"
              f"{c['start'] - t['X']}")
    print('\ncase\tplanted\tfound\texact_TSD\tcons_ok\tstrand_ok')
    tot = collections.Counter()
    for k, s in stat.items():
        print(f"{k}\t{s['planted']}\t{s['found']}\t{s['exact_TSD']}\t{s['cons_ok']}\t{s['strand_ok']}")
        tot.update(s)
    print(f"ALL\t{tot['planted']}\t{tot['found']}\t{tot['exact_TSD']}\t{tot['cons_ok']}\t{tot['strand_ok']}")
    # a second call within --tol of an already matched truth site is a duplicate of that site, not a false call
    dup, false = [], []
    for i, c in enumerate(calls):
        if i in used:
            continue
        near = [t['id'] for t in truth if t['chrom'] == c['chrom'] and abs(c['start'] - t['X']) <= a.tol]
        if near:
            dup.append((c, near))
        else:
            false.append(c)
    print(f'\ncalls {len(calls)}, matched {len(used)}, duplicate {len(dup)}, false {len(false)}')
    for c, near in dup:
        print(f"DUPLICATE\t{c['chrom']}\t{c['start']}-{c['end']}\t{','.join(c['cons'])}\t{c['strand']}\t{c['freq']}\t"
              f"{c['kind']}\t{c['support']}\tsecond call at truth {','.join(near)}")
    for c in false:
        what = 'nothing planted'
        for d in dels:
            if d[0] == c['chrom'] and int(d[1]) - 300 <= c['start'] <= int(d[2]) + 300:
                what = f'deleted reference copy {d[1]}-{d[2]}'
        if what == 'nothing planted':
            for r in refs:
                if r[0] == c['chrom'] and int(r[1]) - 300 <= c['start'] <= int(r[2]) + 300:
                    what = f'reference copy {r[1]}-{r[2]}'
                    break
        print(f"FALSE\t{c['chrom']}\t{c['start']}-{c['end']}\t{','.join(c['cons'])}\t{c['strand']}\t{c['freq']}\t{c['kind']}\t{c['support']}\t{what}")


if __name__ == '__main__':
    main()
