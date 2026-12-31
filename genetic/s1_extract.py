"""One streaming pass over the LDL file.
Writes: window_<GENE>.tsv (every row in the window), ldl_bins.tsv (best 5 eligible variants per 10 kb bin),
ldl_bin_info.tsv (per bin: eligible count, any p<5e-8), s1_counts.tsv."""
import gzip, heapq, os
from common import *

fn = os.environ['MEDDATA'] + '/lipid_cad/LDL_INV_EUR_HRC_1KGP3_others_ALL.meta.singlevar.results.gz'
auto = {c.encode(): c for c in AUTOSOMES}
win = {}
for g, (c, a, b) in WINDOWS.items():
    win.setdefault(c, []).append((a, b, g))
out = {g: open('window_%s.tsv' % g, 'w') for g in GENES}
for o in out.values():
    o.write('rsid\tchr\tpos\tref\talt\tn\taf\tbeta\tse\tneglog10p\n')
top, cnt, gws = {}, {}, set()
rows = autorows = elig = bad = 0
with gzip.open(fn, 'rb') as f:
    head = f.readline().decode().rstrip('\n').split('\t')
    assert head[:11] == ['rsID', 'CHROM', 'POS_b37', 'REF', 'ALT', 'N', 'N_studies', 'POOLED_ALT_AF',
                         'EFFECT_SIZE', 'SE', 'pvalue_neg_log10'], head
    for line in f:
        rows += 1
        p = line.split(b'\t', 11)
        c = auto.get(p[1])
        if c is None:
            continue
        autorows += 1
        try:
            pos = int(p[2]); af = float(p[7]); b = float(p[8]); se = float(p[9]); lp = float(p[10])
        except ValueError:
            bad += 1
            continue
        key = (c, (pos - 1) // BIN)
        if lp > 7.30103:
            gws.add(key)
        if c in win:
            for a, z, g in win[c]:
                if a <= pos <= z:
                    out[g].write('\t'.join([p[0].decode(), c, str(pos), p[3].decode(), p[4].decode(), p[5].decode(),
                                            p[7].decode(), p[8].decode(), p[9].decode(), p[10].decode()]) + '\n')
        ref, alt = p[3].decode(), p[4].decode()
        if not eligible(ref, alt, af, se):
            continue
        elig += 1
        cnt[key] = cnt.get(key, 0) + 1
        h = top.get(key)
        item = (abs(b / se), -pos, ref, alt, af, b, se, p[0].decode())
        if h is None:
            top[key] = [item]
        elif len(h) < 5:
            heapq.heappush(h, item)
        elif item > h[0]:
            heapq.heapreplace(h, item)
for o in out.values():
    o.close()
with open('ldl_bins.tsv', 'w') as o:
    o.write('chr\tbin\tpos\tref\talt\taf\tbeta\tse\tabsz\trsid\n')
    for key in sorted(top, key=lambda k: (int(k[0]), k[1])):
        for z, mpos, ref, alt, af, b, se, rsid in sorted(top[key], reverse=True):
            o.write('%s\t%d\t%d\t%s\t%s\t%r\t%r\t%r\t%r\t%s\n' % (key[0], key[1], -mpos, ref, alt, af, b, se, z, rsid))
with open('ldl_bin_info.tsv', 'w') as o:
    o.write('chr\tbin\tn_eligible\tany_gws\n')
    for key in sorted(set(cnt) | gws, key=lambda k: (int(k[0]), k[1])):
        o.write('%s\t%d\t%d\t%d\n' % (key[0], key[1], cnt.get(key, 0), key in gws))
with open('s1_counts.tsv', 'w') as o:
    o.write('rows\t%d\nautosomal_rows\t%d\neligible\t%d\nunparsed\t%d\nbins\t%d\nbins_with_gws\t%d\n'
            % (rows, autorows, elig, bad, len(cnt), len(gws)))
print(open('s1_counts.tsv').read())
for g in GENES:
    print(g, sum(1 for _ in open('window_%s.tsv' % g)) - 1, 'rows')
