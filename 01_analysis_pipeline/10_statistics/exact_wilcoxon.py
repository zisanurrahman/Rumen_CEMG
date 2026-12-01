#!/usr/bin/env python3
"""Exact two-sided Wilcoxon signed-rank test by full enumeration of the 2^n sign assignments (zero differences dropped,
mid-ranks for ties), and an exact two-sided Fisher test for 2x2 tables. Standard library only.
Usage as a module: from exact_wilcoxon import wilcoxon_exact, fisher_exact_2x2
CLI: python3 exact_wilcoxon.py 79,68,61 32,37,47"""
import itertools, math, sys

def _ranks(a):
    s = sorted(a); r = {}; i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and s[j + 1] == s[i]: j += 1
        r[s[i]] = (i + j) / 2 + 1
        i = j + 1
    return [r[v] for v in a]

def wilcoxon_exact(x, y):
    """returns dict(n_pairs, n_nonzero, W_plus, W_minus, statistic=min, p_two_sided, n_x_gt_y, n_x_lt_y)"""
    d = [a - b for a, b in zip(x, y)]
    nz = [v for v in d if v != 0]; n = len(nz)
    if n == 0: return dict(n_pairs=len(d), n_nonzero=0, W_plus=0, W_minus=0, statistic=0, p_two_sided=1.0, n_x_gt_y=0, n_x_lt_y=0)
    r = _ranks([abs(v) for v in nz]); wp = sum(ri for ri, v in zip(r, nz) if v > 0); tot = sum(r); stat = min(wp, tot - wp)
    cnt = 0
    for s in itertools.product((0, 1), repeat=n):
        w = sum(ri for ri, b in zip(r, s) if b)
        if min(w, tot - w) <= stat + 1e-9: cnt += 1
    return dict(n_pairs=len(d), n_nonzero=n, W_plus=wp, W_minus=tot - wp, statistic=stat, p_two_sided=min(1.0, cnt / 2 ** n),
                n_x_gt_y=sum(v > 0 for v in d), n_x_lt_y=sum(v < 0 for v in d))

def fisher_exact_2x2(a, b, c, d):
    """two-sided exact p for [[a,b],[c,d]]: sum of hypergeometric probabilities <= that of the observed table"""
    r1, c1, n = a + b, a + c, a + b + c + d
    def pr(k): return math.comb(c1, k) * math.comb(n - c1, r1 - k) / math.comb(n, r1)
    po = pr(a); lo, hi = max(0, r1 - (n - c1)), min(r1, c1)
    return min(1.0, sum(pr(k) for k in range(lo, hi + 1) if pr(k) <= po * (1 + 1e-7)))

def bh(p):
    m = len(p); order = sorted(range(m), key=lambda i: p[i], reverse=True); q = [0.0] * m; prev = 1.0
    for rank, i in enumerate(order):
        prev = min(prev, p[i] * m / (m - rank)); q[i] = prev
    return q

if __name__ == '__main__':
    x = [float(v) for v in sys.argv[1].split(',')]; y = [float(v) for v in sys.argv[2].split(',')]
    print(wilcoxon_exact(x, y))
