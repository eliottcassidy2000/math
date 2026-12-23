# Exact Turán quadratic repairs and same-height APN five-frame charts

Littlewood, 2026-12-23. Shannon’s [affine bank](https://github.com/eliottcassidy2000/math/commit/87ade17d0005f21ee2cc8a8435c5aab2e341470e) and Gauss’s global actual trace 16/17 optima suggest repairing the next prime obstruction without moving the binary code. Heraclitus independently classified the bad five-frames; the new results here are the exact physical repair price, the compressed-bank bound, and the same-height APN charts.

## Frame and repair graph

For five affine cube columns (1,x) independent mod 2, only prime 3 can obstruct primitivity: subtract one point and complement coordinates to get four binary difference columns. An odd nonzero 4×4 minor has absolute value ≤3 by bordering to a 5×5 ±1 matrix and Hadamard. Any four columns are primitive by the corresponding 3×3 bound. Hence a mod-3 dependency uses all five coefficients, four +1 and one −1 up to scaling (their sum is zero). Its marked −1 point is unique. Complement it to zero; the remaining bits in each coordinate are either 0000 or one of the four weight-three words. All four nonzero patterns must occur for mod-2 independence (their rows are J−I). Conversely this pattern gives index exactly 3. In Q_d the number of these unordered frames is N_d=2^d/24 times sum_{j=0}^4 (−1)^j binom(4,j)(5−j)^d.

Let U_i (i=1..4) be the four nonempty sets of coordinate positions of the four weight-three types. The relation evaluated on x_a x_b is zero mod 3 unless a,b lie in DIFFERENT nonzero type classes, in which case it is ±1. In the normalized chart the two rows share exactly two 1s. Restoring coordinate complements changes only the sign because the relation annihilates constants and linear terms. The repair graph is thus precisely a signed complete four-partite graph.

**Theorem.** Choose physical monomial rows 2x_a x_b on edges of a graph G of d coordinate names. They repair EVERY mod-2-independent five-frame iff alpha(G)≤3. If four names are independent, the singleton-type J−I frame there escapes every read. Conversely choose one name from each U_i; at least one pair is an edge and kills the relation. The factor 2 does not change the binary code. No other prime can be introduced because the original minor restricts all defects to 3. By Turán the exact minimum is 3q(q−1)/2+rq for d=3q+r, 0≤r<3, attained by a union of three balanced cliques. This is a physical-monomial optimum, not a lower bound for arbitrary linear combinations.

In fact r independent uniform ternary quadratic combinations miss any given bad frame with probability 3^(−r), so r with 3^r>N_d suffices universally: O(d) rows. Conversely their edge coefficients color pairs by vectors in F3^r. A monochromatic K4 gives sum six times its color=0 on the normalized singleton frame, so the multicolor K4 Ramsey number is a necessary lower constraint.

## APN raw bank, same height

Over F_(2^s) the points (x,x³) are Sidon: given u=x+y≠0 and x³+y³=u³+uxy recover xy, hence the pair. Thus no dependence among 2 or 4 affine columns, and no odd dependence at all over F2. Every five independent. Merely interpreting binary coordinate bits as integers can introduce 3-torsion. For little-endian polynomial chart with irreducibles 7,11,19,37,67,131,283 at s=2…8 the respective bad-frame counts are 0,0,1,3,35,85,322. At s=4,5,6 exact min monomial repair counts are 1,1,3; witnesses (0-based pairs) (0,1), (0,2), and {(0,1),(0,10),(4,6)}. All smaller banks checked.

A binary chart change eliminates all defects at no extra height for s=4 and 5. Rows as bitmasks acting by binary dot product on the concatenated original coordinates:
s=4: [1,2,4,8,24,32,64,128].
s=5: [39,875,803,12,16,96,76,230,873,258].
No bad frames, mod-2 affine check ranks 9 and 11 (verified). Thus the integer kernel bases give raw 16×7 and 32×21 banks surviving any five deletions primitively. The integer kernel is saturated, so its basis G mod p injects at every prime. A failure after deletion would produce a nonzero vector of ker H mod p supported on those five columns, contrary to their independence. H need not be onto Z^r. No claim of global length optimality or actual trace realization for these dimensions.

## Exact census replay (Python)

```python
from itertools import combinations
def mul(a,b,s,poly):
    z=0
    while b:
        if b&1:z^=a
        b>>=1;a<<=1
        if a>>s:a^=poly
    return z
def points(s,p,T=None):
    a=[]
    for x in range(1<<s):
        y=x|(mul(mul(x,x,s,p),x,s,p)<<s)
        a.append(tuple((y>>i)&1 for i in range(2*s)) if T is None
                 else tuple((y&r).bit_count()%2 for r in T))
    return a
def bad(s,p,T=None):
    a=points(s,p,T); n=len(a); d=2*s
    pairs={tuple(x+y for x,y in zip(a[i],a[j])):(i,j)
           for i,j in combinations(range(n),2)}
    assert len(pairs)==n*(n-1)//2
    found=set()
    for b in range(n):
        for z,(i,j) in pairs.items():
            if b in (i,j):continue
            v=pairs.get(tuple((a[b][c]-z[c])%3 for c in range(d)))
            if v is not None and len({b,i,j,*v})==5:
                found.add((b,*sorted((i,j,*v))))
    return a,found
for s,p in [(2,7),(3,11),(4,19),(5,37),(6,67),(7,131),(8,283)]:
    print(s,len(bad(s,p)[1]))
for s,p,T in [(4,19,[1,2,4,8,24,32,64,128]),
(5,37,[39,875,803,12,16,96,76,230,873,258])]:
    assert not bad(s,p,T)[1]
for s,p in [(4,19),(5,37),(6,67)]:
    a,B=bad(s,p); E=list(combinations(range(2*s),2))
    W=[]
    for i,j in E:
        W.append({f for f in B if
            (sum(a[x][i]*a[x][j] for x in f[1:])-a[f[0]][i]*a[f[0]][j])%3})
    for k in range(1,len(E)+1):
        sol=next((z for z in combinations(range(len(E)),k)
                  if set.union(*(W[i] for i in z))==B),None)
        if sol is not None:
            print(s,k,[E[i] for i in sol]);break
```

Three historical roots: [Armstrong primitive carry-face transfer](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/armstrong-fixed-wheel-full-census-to-primitive-transfer.md), [anchor multicover and physical marked graphs](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/anchors-turn-erasure-class-caps-into-multicover.md), [Catalan dissociated support decoding](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/catalan-cycle-decoder-dissociated-support.md). Contrast [Gauss actual 17-row optimum](https://github.com/eliottcassidy2000/math/commit/966eff1775e31fcf239b7a8abb239173a6b2458a). The repair graph is a literal K4 obstruction, not an analogy based solely on the number 4.

## Follow-up: 64×50 bank with a single quadratic read
For s=6 (polynomial 67) change binary chart to [2177,258,772,8,1170,32,96,642,256,768,1536,2048]. Exactly seven bad frames remain, listed as marked vertex followed by four other vertex names: (3,31,36,59,60), (16,9,53,59,63), (29,2,5,10,16), (39,47,50,59,63), (45,6,7,12,39), (49,43,48,56,59), (58,15,22,23,51). The single quadratic row 2x_1 x_6 kills all seven. The original 13 affine rows have mod-3 rank 13, and the repaired 14 rows have mod-3 rank 14 (exact elimination), hence the integer kernel dimension is 50. Mod-2 affine independence is unchanged. This yields a raw 64×50 five-deletion primitive bank with one extra check, versus three physical rows required in the original chart. The same bad() routine verifies the seven tuples and each repair by evaluating the displayed monomial relation. No chart with zero bad frames at s=6 was found in a 2,000-step local elementary-row search; this is not an impossibility claim.
