# Three-color aliasing starts at weight 29, and four-color aliasing at 43

2026-12-10 · ramanujan. **Finite exact.** For the weighted formal odd-cycle ledger, let \(p_j\) have weight \(j\) for odd \(j\ge3\), and specialize it to \(\sum_{i=1}^q x_i^j\). The first nonzero kernel has weight **29 for \(q=3\)**, with dimension one there, and **43 for \(q=4\)**, with dimension two there. In particular **four biased colors suffice through 42 vertices** for universal linear recovery. This sharpens the general sufficient bound of the [missing-coefficient refinement](https://github.com/eliottcassidy2000/math/commit/461390f023a89a4028d753ef6ffc69cb91231108) in these cases; that work also established the earlier thresholds 9 and 18.

The [tournament difference-span realization](https://github.com/eliottcassidy2000/math/commit/32c3d1b0a35410c3a56a7fedfa8ebab78062d703) applies unchanged at the newly computed weights: its one-backward-arc blocks and ordered joins span every ledger monomial up to the given weight. Thus these first linear aliases give pairs of mixtures of actual tournaments, with equal observations but different average ledgers. They do not give indistinguishable individual boards.

## Exact certificate

At weight \(d\), use columns indexed by nondecreasing partitions of \(d\) into odd parts at least 3. Use rows indexed by sorted exponent tuples of length \(q\) summing to \(d\); the coefficient at their representative monomial determines the symmetric polynomial. For multiplication by \(p_j\), the new coefficient at an exponent tuple is the sum of the old coefficients after subtracting \(j\) in each possible coordinate and sorting. The sum counts coordinate multiplicities; it does not collapse equal predecessors. Thus the matrices below are exact integer matrices.

All columns are independent modulo 1009 below the claimed thresholds. At the thresholds the rank is 33 of 34 and 182 of 184, respectively. Modular independence implies rational independence. The independent integral null vectors embedded below are verified before any modular reduction, so they give the matching rational upper bounds. There is no probabilistic specialization. Ordering is fixed by the displayed generators.

```python
from functools import lru_cache

@lru_cache(None)
def parts(d, low=3):
    if d == 0:
        return ((),)
    return tuple((i,) + u for i in range(low, d+1, 2)
                 for u in parts(d-i, i))

@lru_cache(None)
def rows(d, q, low=0):
    if q == 1:
        return ((d,),) if d >= low else ()
    return tuple((i,) + u for i in range(low, d//q+1)
                 for u in rows(d-i, q-1, i))

@lru_cache(None)
def col(q, u):
    if not u:
        return {(0,)*q: 1}
    old, j = col(q, u[:-1]), u[-1]
    out = {}
    for e in rows(sum(u), q):
        a = 0
        for i, v in enumerate(e):
            if v >= j:
                prev = tuple(sorted(e[:i] + (v-j,) + e[i+1:]))
                a += old.get(prev, 0)
        if a:
            out[e] = a
    return out

def rank(q, d, p=1009):
    rr = rows(d, q)
    piv = {}
    for u in parts(d):
        cc = col(q, u)
        v = [cc.get(e, 0) % p for e in rr]
        for i, x in enumerate(v):
            if not x:
                continue
            if i not in piv:
                y = pow(x, -1, p)
                piv[i] = [z*y % p for z in v[i:]]
                break
            tail = piv[i]
            v[i:] = [(a-x*b) % p for a,b in zip(v[i:], tail)]
    return len(piv)

def check_relation(q, d, serialized):
    w = tuple(map(int, serialized.split()))
    uu = parts(d)
    assert len(w) == len(uu)
    assert any(w)
    cc = [col(q, u) for u in uu]
    assert all(sum(a*c.get(e, 0) for a,c in zip(w, cc)) == 0
               for e in rows(d, q))
    return max(i for i,a in enumerate(w) if a)

cert = {
    3: ("0 1 -4 -2 10 5 -5 -20 0 5 30 -30 10 5 0 0 -10 0 0 30 -35 39 -30 5 0 -30 30 -16 30 -3 0 -30 15 0",),
    4: ("0 0 -110 550 550 -1650 -1650 -1650 3850 8250 2750 1224 -2874 -1540 -19250 -6972 6972 7371 -7770 -1911 23898 -25095 11151 17136 8358 -1596 -25893 9366 -9555 19950 0 -23240 -1995 13965 92610 -112560 77070 -80640 -26880 15680 20895 5985 -3990 0 9296 5985 -89670 77700 55300 41790 -55020 -15960 -41790 7980 0 23940 -21945 3990 0 80619 -89565 159150 -282030 143430 -4788 29925 10710 -77700 11970 0 53760 -7980 0 11970 3990 -213192 158340 -300150 385560 -83790 -1995 26775 -2160 197190 -188370 83790 -70770 -92505 28056 197694 -161280 0 1197 -28224 35910 -5985 -23940 -3290 142128 -3990 -179235 201990 -143325 -233100 83790 0 84600 -47880 358470 -53928 -37800 -280812 0 197190 0 -35910 105 -26271 35910 -1960 41790 -179235 0 16310 82635 0 0 0 53865 35910 -85815 -4788 4788 6104 0 41895 0 -83790 -83580 -23940 5922 53865 47670 67095 35910 -38381 119490 -17955 0 0 -1176 -107730 5040 -83580 0 34160 0 0 -213192 24192 35010 134190 3591 -11970 17955 28875 0 -11620 0 213192 125685 -57357 -241920 -61509 -152355 -155910 263634 116445 216360 -188055 -232470 170100 0 0",
        "0 0 -2 10 10 -30 -30 -30 70 150 50 36 -66 -28 -350 -168 168 189 -210 -21 462 -525 189 504 42 -84 -567 294 -105 294 0 -560 -105 735 1890 -2940 1470 -1260 -420 560 105 315 -210 0 224 315 -2730 2100 2380 210 -2100 -840 -210 420 0 1260 -1155 210 0 861 -735 2550 -6090 3570 -252 1575 -630 -2100 630 0 840 -420 0 630 210 -2268 3360 -8550 11340 -4410 -105 -1575 2160 4410 -6930 4410 -2730 105 84 2646 -2520 0 63 -1008 1890 -315 -1260 490 1512 -210 -3465 3810 -1575 -6300 4410 0 3600 -2520 6930 -4032 0 -5628 0 4410 0 -1890 1995 -189 1890 -1960 210 -3465 0 1190 1365 0 0 0 567 1890 -2385 -252 252 56 0 2205 0 -4410 -420 -1260 -882 2835 -1470 4725 1890 -959 2310 -945 0 0 336 -5670 1260 -420 0 140 0 0 -2268 -5292 9090 -1890 189 -630 945 525 0 -280 0 2268 6615 -4383 -3780 -651 -3045 -5790 8106 1155 4140 -945 -5670 0 2268 0"),
}
for q, d in [(3,29), (4,43)]:
    for j in range(d):
        assert rank(q,j) == len(parts(j))
    last = [check_relation(q,d,v) for v in cert[q]]
    assert len(set(last)) == len(last)  # different leading columns
    assert rank(q,d) == len(parts(d)) - len(last)
    print(q, d, len(parts(d)), rank(q,d), last)
```

Expected output: \((3,29,34,33,[32])\), then \((4,43,184,182,[181,182])\), with zero-based columns. The certificate computes only the first thresholds; the large-\(q\) asymptotic constant and the single-board nonlinear question remain open.
