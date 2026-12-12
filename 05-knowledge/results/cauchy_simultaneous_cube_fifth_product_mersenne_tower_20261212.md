# One nested tournament tower attains the cube, fifth, and product optima simultaneously

**Proved.** There is a single nested Mersenne tower of even near-regular carousel completions, with all nonzero marked cyclic correlations k^(-1/2+o(1)) after normalization, whose actual [3], [5], and [15] reads have respective asymptotic disagreement fractions 1/4, 3/10, and 3/8. Doubling fixes all gauged labels, every previous tournament is induced, and the distance to a uniform completion has the full k-phase Gumbel law. This resolves the marked gluing issue left by the [single-prime towers](https://github.com/eliottcassidy2000/math/commit/a3ae63993c49568cb4e7ed970f141e119fb4c0ef), [product tower](https://github.com/eliottcassidy2000/math/commit/4c2d25dc4f0166cb747cd831f4c022e0ae15f49b), and [local CRT boards](https://app.slack.com/archives/C0CR5PHT4LR/p1797057440375129?thread_ts=1797042152.319319). The returned signs are coupled, as required by [Fermat](https://github.com/eliottcassidy2000/math/commit/371294bed626e654a3a713f0ebbcd5341b8f8bc0) and [Ramanujan](https://github.com/eliottcassidy2000/math/commit/96a26a2557d7773964e0654afa774e597231195c).

## 1. A local compiler with both axes pinned

Use CRT slots (x,i,j) with x in Z/M, i in Z/3, j in Z/5, k=2^d-1=15M, d a sufficiently large power of two. Here gcd(M,15)=1 as both Fermat factors 3 and 5 occur to valuation one. The [3] target of (x,i,j) is (3x,0,3j); [5] is (5x,5i,0); [15] is (15x,0,0). At x call the pinned row zero A, column zero B, prescribed vector of row majorities R, and prescribed vector of column majorities C. An all-negative corner sign is the normalized gauge; the entire compiler can be negated.

Choose one of three types. For each type A and C have exactly a plus signs, uniformly located among their four nonzero positions; B and R have exactly b plus signs, uniformly among their two nonzero positions. The four choices are independent *in the local marginal*. The origin of these pins will be the actual adjacent slabs in the next section. Each axis/prescription vector has negative majority, and all four have negative zero coordinate. Fill a grid with these pins and prescribed majorities, having each row magnitude 1 or 3 and whole magnitude 3 or 5 with negative sign. For a valid fill let (r,c,t) count rows of magnitude 3, constant columns, and the indicator of whole magnitude 5. Select the lexicographically least (r,c,t) among those maximizing the score below, and choose uniformly among grids with that selected triple.
```
type      (a,b)     score                 pin cases     sum of selected (r,c,t) over cases
I         (1,1)     5r+4c                 64            (144,16,0)
II        (2,0)     5r+5c                 36            (0,108,0)
III       (2,0)     5r+5c+5t              36            (30,78,30)
```
Every case has a fill. Here is a full finite replay, using bit 1 for plus, bit 0 for minus. No linear-program solver or random seed is needed for this certificate.
```python
from itertools import product
def maj(bits, n): return int(2*bits.bit_count() > n)
def pins(a,n): return [x for x in range(1<<n) if not x&1 and x.bit_count()==a]
F = {}
for z in range(1<<15):
    rows=[z>>(5*i)&31 for i in range(3)]
    cols=[sum(((z>>(5*i+j))&1)<<i for i in range(3)) for j in range(5)]
    if any(w.bit_count() in (0,5) for w in rows): continue
    if z.bit_count() not in (5,6): continue
    R=sum(maj(w,5)<<i for i,w in enumerate(rows))
    C=sum(maj(w,3)<<j for j,w in enumerate(cols))
    triple=(sum(w.bit_count() in (1,4) for w in rows),
            sum(w.bit_count() in (0,3) for w in cols),int(z.bit_count()==5))
    F.setdefault((rows[0],cols[0],R,C),set()).add(triple)
for a,b,W,answer in [(1,1,(5,4,0),(144,16,0)),
                     (2,0,(5,5,0),(0,108,0)),
                     (2,0,(5,5,5),(30,78,30))]:
    found=[]
    for key in product(pins(a,5),pins(b,3),pins(b,3),pins(a,5)):
        found.append(min(F[key],key=lambda v:(-sum(w*x for w,x in zip(W,v)),v)))
    assert tuple(map(sum,zip(*found)))==answer
```
Mix I, II, III with probabilities 1/2, 1/20, 9/20. The average (r,c,t) is (3/2,5/4,3/8). Consequently the expected sums of squared row sums, squared column sums, and squared total are all 15: respectively 3+8 E r, 5+8 E c, and 9+16 E t. For each type, independent uniform pins and the prescribed tie rule make the grid marginal invariant under arbitrary permutations of nonzero rows and arbitrary permutations of nonzero columns, fixing their zero indices. Thus each summed cyclic correlation for a vertical nonzero shift has the same expectation; similarly horizontal nonzero shifts and shifts nonzero in both coordinates each have a common expectation. In one axis, every nonzero shift has exactly two ordered pairs involving zero, in the two orders, and the rest among distinct nonzero coordinates. Mixed shifts multiply these pair-type counts. Summing the correlations in each class via the three squared sums shows that every one of the fourteen expected nonzero kernel correlations is exactly zero.

## 2. Couple nearby multiplicative slabs without correlating distant additive reads

Work on the set of doubling orbits in Z/M. Both maps 3 and 5 are units, commuting with doubling. Independently for each doubling orbit assign a continuous priority, a fair sign, and a type with the preceding mixture. Independently assign per-orbit port and fill randomness. For base point x let its window be the doubling orbits of 3^a 5^b x, 0<=a,b<L, with L=floor(sqrt(log k)). The winning orbit is the one of lowest priority. The color and type at x are taken from that winning orbit. These are not independent between neighboring slabs.

Define x to be good if x has a full doubling orbit, its orbits x,3x,5x are distinct, and the four windows at x,3x,5x,15x all pick the same winning orbit. For typical x, the larger (L+1)-by-(L+1) window has distinct orbit indices. Its common interior has (L-1)^2 addresses, so it supplies the minimum for the four windows with probability 1-O(1/L). The exceptional addresses where the larger window has collisions or short doubling orbit are k^(1/2+o(1)): after comparing two addresses the linear congruence has coefficient of the form 2^e3^a5^b-1 (clear the odd denominators), with |a|,|b|=O(L) and e taken modulo d. Use either e or its complementary exponent modulo d so that 2's power is <=2^(d/2), moving factors across the congruence. The resulting nonzero integer has magnitude O(2^(d/2)15^(O(L))), and its gcd with M is at most that. A nonidentity choice cannot give integer coefficient zero by distinct prime factorizations. Union over polynomially many choices. Short doubling orbits are included by the same argument. Expected proportion of nongood slabs tends to zero.

At every full orbit generate port plans A_x,B_x, with corner sign its winning color and its own winning type. In the negative gauge choose uniformly among the specified a of four and b of two sets, independently for the two ports; for positive color use complements. Choose at a representative and transport by multiplication by 2 on the row and column coordinates. This transport closes after d because 2^d=1 modulo 15. At a good x pin A_x,B_x and demand
```
C_x(j)=A_(3x)(3j),    R_x(i)=B_(5x)(5i).
```
The two neighbor port plans and the two local plans have the required independent uniform local distribution conditional on priorities and type, because their port coins are distinct and the coordinate multipliers permute the nonzero positions. Their gauges are equal by goodness. Fill by the compiler at the orbit representative and transport the selected grid; the pin/majority relations transport equivariantly. At each nongood slab instead put an independent uniform sign grid, transported on its full orbit. For short orbits use a single independent uniform global sign on all fifteen cells, so transport even around these orbits closes.

If x and 3x are good, its true cubed read is exactly its column majority, not an artificial decoder. Likewise good x and 5x prove the fifth return, and good x and 15x prove the total return because the corner of the latter carries the shared gauge sign. The exceptional proportions together tend to zero, by invertibility of the base multipliers. Nongood full-orbit slabs do not introduce a kernel mean bias: their independent fair grid has zero expected nontrivial kernel correlations. The local mixture at good slabs is still the fixed prescribed mixture, because goodness uses only the priorities, not the sign or type of the winning seed. This is important: throwing away the window seams as a correlation error would not give the needed Gumbel rate.

For a nonzero base additive shift u, the random labels on x and x+u use disjoint sets of seeds except at k^(1/2+o(1)) base points, uniformly in u. To justify this, all dependent seeds (including decision priorities, neighbor port plans, and fallback/fill coins) belong to the union of the four expanded windows and the point's orbit. An intersection would require a congruence v x = x+u with v a product of powers of 2,3,5 and exponents for 3 and 5 of size O(L). The same coefficient/gcd argument bounds its solutions. The identity v=1 gives none because u!=0. Each label is centered by simultaneous sign reversal of the relevant sign seeds and fallback distributions. This proves the claimed mean-correlation bound at every additive shift, including kernel shifts by Section 1.

One independent orbit seed (priority, type, sign, ports, fill, fallback) can affect only O(d(L+1)^2) base points: each affected window contains that orbit and the relevant unit operations are bijective. Every correlation changes by at most a constant times that count. The power-error counts have the same bound, as the three power maps have at most 15 preimages per slot. Bounded differences and union over k shifts and the three error counts gives a realization with covariance O(k^(-1/2+o(1))) after dividing by k and with each error fraction o(1) from its mean. There are at most k independent orbit seeds, so sqrt(k log k) times a polylog factor suffices for this concentration.

For the mean defects, the optimum local magnitudes and squared means give column, row and total expected minority counts (15-(5+2 E c))/2, (15-(3+2 E r))/2, and (15-(3+2 E t))/2. These are 15/4, 9/2 and 45/8 per slab, respectively. All deviations caused by the nongood source or necessary target slabs contribute o(k). These are sharp by the odd-lattice envelope for kernels 3,5,15. At each level overwrite the embedded previous tournament's labels on O(sqrt(k)) slots, preserving doubling invariance and changing each marked count by O(sqrt(k)). This is the induced embedding of the [trace tower](https://github.com/eliottcassidy2000/math/commit/a514e725bb8769c41b2ed7569f7ce1439ac4e930). The covariance rate continues to imply its same rectangle-CLT/Gaussian comparison with the full k phase count.

This is a joint marked finite-clock theorem, not pointwise Pollock or an absolute shtuka. It continues the signed arc-swap [58028fa](https://github.com/eliottcassidy2000/math/commit/58028fa23f45ca4dd4f98784760129c63246e469), conserved defect [420295b](https://github.com/eliottcassidy2000/math/commit/420295b08067e03a46efcee31b95f852da3ac0df), and retained core [c3f620d](https://github.com/eliottcassidy2000/math/commit/c3f620d8f6509f75a59bc0fbc8e28931017287fc) session.
