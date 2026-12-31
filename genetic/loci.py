"""Greedy lead-variant clumping and replication counts.
A hit is (trait, chrom, pos, mlog10p, publication, accession, variant, ancestry 1=Eur only 2=non-Eur only 0=other)."""
import bisect, collections

def clump(order, W):
    """order: (chrom, pos) pairs, strongest first. Returns a locus number for each."""
    leads = {}; ids = []; n = 0
    for c, p in order:
        L = leads.get(c)
        if L is None: L = leads[c] = ([], [])
        xs, idx = L
        j = bisect.bisect_left(xs, p)
        best = None
        if j < len(xs) and xs[j] - p <= W: best = j
        if j > 0 and p - xs[j - 1] <= W and (best is None or p - xs[j - 1] < xs[best] - p): best = j - 1
        if best is None:
            xs.insert(j, p); idx.insert(j, n); ids.append(n); n += 1
        else:
            ids.append(idx[best])
    return ids, n

def evaluate(hits, keycat, W):
    bykey = collections.defaultdict(list)
    for h in hits: bykey[h[0]].append(h)
    cat = collections.defaultdict(collections.Counter)
    per = {}
    flagged = collections.defaultdict(list)  # category -> (mlog, chrom, pos, replicated)
    for k, hh in bykey.items():
        hh.sort(key=lambda h: (-h[3], h[1], h[2]))
        ids, n = clump([(h[1], h[2]) for h in hh], W)
        pubs = [set() for _ in range(n)]; accs = [set() for _ in range(n)]; anc = [set() for _ in range(n)]; rs = [{} for _ in range(n)]
        for h, i in zip(hh, ids):
            pubs[i].add(h[4]); accs[i].add(h[5]); anc[i].add(h[7]); rs[i].setdefault(h[6], set()).add(h[4])
        rep = [len(p) >= 2 for p in pubs]
        d = cat[keycat[k]]
        npub = len({h[4] for h in hh})
        d['keys'] += 1; d['keys_2pub'] += npub >= 2
        d['loci'] += n; d['rep_pub'] += sum(rep); d['rep_acc'] += sum(len(a) >= 2 for a in accs)
        d['rep_rs'] += sum(any(len(v) >= 2 for v in r.values()) for r in rs)
        d['rep_anc'] += sum(1 in a and 2 in a for a in anc)
        per[k] = (n, sum(rep), npub)
        for h, i in zip(hh, ids):
            flagged[keycat[k]].append((h[3], h[1], h[2], rep[i]))
    def uniq(fl):
        fl.sort(key=lambda x: (-x[0], x[1], x[2]))
        ids, n = clump([(x[1], x[2]) for x in fl], W)
        good = {i for i, x in zip(ids, fl) if x[3]}
        return n, len(good)
    every = []
    for c, fl in flagged.items():
        cat[c]['uniq'], cat[c]['uniq_rep'] = uniq(fl)
        every += fl
    au, ar = uniq(every)
    return dict(cat=cat, per_key=per, all_uniq=au, all_uniq_rep=ar)
