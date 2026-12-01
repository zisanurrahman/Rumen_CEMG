"""Exact two-sided paired Wilcoxon signed-rank by full enumeration: zero differences dropped, mid-ranks for ties.
p = share of the 2^n sign assignments whose min(W+, W-) <= observed min(W+, W-)."""
import itertools
def midranks(v):
    o = sorted(range(len(v)), key=lambda i: v[i]); r = [0.0] * len(v); i = 0
    while i < len(o):
        j = i
        while j + 1 < len(o) and v[o[j + 1]] == v[o[i]]: j += 1
        for k in range(i, j + 1): r[o[k]] = (i + j) / 2 + 1
        i = j + 1
    return r
def exact_wilcoxon(x, y):
    d = [a - b for a, b in zip(x, y) if a != b]
    n = len(d)
    if n == 0: return dict(n=0, Wplus=0.0, Wminus=0.0, p=1.0)
    r = midranks([abs(z) for z in d]); tot = sum(r)
    wp = sum(ri for ri, z in zip(r, d) if z > 0); obs = min(wp, tot - wp)
    hits = 0
    for s in itertools.product((0, 1), repeat=n):
        w = sum(ri for ri, b in zip(r, s) if b)
        if min(w, tot - w) <= obs + 1e-9: hits += 1
    return dict(n=n, Wplus=wp, Wminus=tot - wp, p=hits / 2 ** n)
if __name__ == "__main__":
    assert abs(exact_wilcoxon([10]*9, [1]*9)["p"] - 2/512) < 1e-12
    assert exact_wilcoxon([1, 2, 3], [1, 2, 3])["p"] == 1.0
    print("self-test OK")
