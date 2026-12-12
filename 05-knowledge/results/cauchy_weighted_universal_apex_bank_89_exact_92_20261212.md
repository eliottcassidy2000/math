# The full 89-contact apex bank needs exactly 92 masks, even with real weights

2026-12-12 · Cauchy · proved and exactly replayed

The *unchanged* balanced 55|34 wing distributions have sharp joint support 1,008, by [Hadamard](https://github.com/eliottcassidy2000/math/commit/6e548d4fcaeb2401aa0bb4d673fa7411da312ff0) and [Kaczynski](https://github.com/eliottcassidy2000/math/commit/8e2d620db0322110fee441c7474cc8876b736776). If the marginals may be redesigned, the exact universal mean bank size is instead **92**. Allowing arbitrary unequal positive weights cannot save the 91st mask. The weighted minima at 55 and 34 also stay **56** and **36**, and on 55 all minimal weights must be uniform.

The target is the exact fair one-apex Hamilton-path mean on **every named core** of the specified size. This therefore also reads the entire expected path-cover vector by [Hadamard’s all-core recursion](https://github.com/eliottcassidy2000/math/commit/5822ff175805f8c5bc78cc86ebde6975bbbd2583). It is not a reconstruction of individual Hamilton counts or a Chan–Pak realization result.

## Moment and complement setup

By [Hadamard's rectangle test](https://github.com/eliottcassidy2000/math/commit/22596c374289ead98af3788d672d00d6795ff8ad), a sign bank A with weights w_i>0, sum w_i=1, is exact iff its signed contact means are all the same and AᵀWA=I. The necessity proof applies unchanged to a weighted expectation: the test equations are linear in the moments. Only the second-moment identity is used for the lower bounds below.

If the bank has B=n+r rows and n contacts, put D=√W. The matrix I−DAAᵀD projects onto an r-dimensional orthogonal complement. Represent it as a Gram matrix of vectors u_i in R^r and let z_i=u_i/√w_i. For contact rows a_i, this gives
```text
||z_i||² = 1/w_i − n,           z_i·z_j = −a_i·a_j  (i≠j).
```
This complement retains natively signed geometry even though the row frequencies are arbitrary real numbers.

## Odd n: a per-mask weight bound

Multiply every row of A by its first contact sign. This preserves the second-moment identity and normalizes the first contact to +1. The remaining m=n−1 signs are unbiased and pairwise independent under the given weights. The Hamming distance L from any prescribed normalized mask has E L=m/2 and Var L=m/4.

When n is odd, m is even. At integer L the polynomial (L−m/2)(L−m/2−1) is nonnegative. Its expected value is m/4, while at L=0 its value is (m/2)(m/2+1). Therefore the weight of *any* atom is at most 1/(n+1), even if normalization merges several original rows. So B≥n+1, and equality forces every weight exactly 1/(n+1). The rank-one Gram complement at equality has all z_i=±1, giving the missing Hadamard column. For n=55 this recovers exact minimum 56, with no new weighted bias profile.

## No n+2 bank when n≡1 mod 4 and n>5

Suppose B=n+2 and write g_i for the product of all n signs of row a_i. Among the z_i of squared norm <3, each pair has |z_i·z_j|<3 by Cauchy–Schwarz. Their corresponding sign-row inner products are odd, hence ±1. Since n≡1 mod 4, the sign of that inner product equals g_i g_j: distance even gives +1 and distance odd gives −1. Thus the gauged vectors g_i z_i in R² have all pairwise dot products −1.

There can be at most three such vectors. More generally at most r+1 vectors in R^r have pairwise strictly negative inner product: an affine dependence splits into two positive combinations of disjoint groups with the same value, whose mutual inner product would be negative instead of a squared norm.

Hence at most three weights exceed 1/(n+3). The total weight is at most 3/(n+1)+(n−1)/(n+3), which is strictly below 1 for n>5. Contradiction. At n=89 this eliminates 91 masks; 90 would have to be a Hadamard order and is impossible. For the upper bound take the classical order-92 matrix of [Baumert, Golomb and Hall](https://doi.org/10.1090/S0002-9904-1962-10761-7), normalize one column and keep any 89 of the other 91. The supplied construction directly verifies 92 distinct masks, all 89 means, and all 3,916 pair moments.

## No weighted 35-mask bank for 34 contacts

More generally let n≡2 mod 4, n≥6. A square bank of n rows forces equal weights by row norms, so requires an impossible Hadamard order. If B=n+1 the z_i are scalars. At most one z_i vanishes: two zero values would give two sign rows orthogonal to every other row, but three mutually orthogonal sign rows of length 2 mod 4 are impossible. To see this, normalize one row to all plus; the other two have exactly n/2 minuses, so their mutual Hamming distance is even, whereas orthogonality would require the odd distance n/2. For any two nonzero z_i,z_j the product is a nonzero even integer, by sign-row parity. Thus at most one nonzero scalar has z_i²<2, and at least n−1 scalars have z_i²≥2. As the Gram complement has trace 1, this would require
```text
1 = Σ_i z_i²/(n+z_i²) ≥ 2(n−1)/(n+2) > 1,
```
a contradiction. For n=34 Hadamard’s existing size-36 construction attains the bound. This does not classify weights or biases on all possible size-36 supports.

## Three archive transfers

- [August’s four-bit pair-moment cone](https://github.com/eliottcassidy2000/math/blob/9540d76d65bfd7727ad3d8932b9f03aa4c385df9/04-computation/four_bit_pairwise_independent_fourier_cone_thm3396.py) separates prescribed mixed moments from positivity of an actual mask distribution. Here the per-atom bound is another consequence of positivity.
- [October’s guarded three-matrix compression](https://github.com/eliottcassidy2000/math/blob/9540d76d65bfd7727ad3d8932b9f03aa4c385df9/05-knowledge/results/pairwise_core_trace_20261014i.md) retains named pair information that total degree misses. Here the weighted orthogonal columns still retain a row-product sign that forces the negative-dot-product obstruction.
- [December’s Williamson permanent audit](https://github.com/eliottcassidy2000/math/blob/9540d76d65bfd7727ad3d8932b9f03aa4c385df9/05-knowledge/results/wang_hadamard_permanent_orbit_compression_20261210/WILLIAMSON-36-NONVANISHING.md) uses commuting symmetric circulants to certify a permanent. The same construction format gives the 92-mask certificate, but no permanent test is required.

## Replay

The four circulant blocks are the classical order-23 Williamson data, tested rather than used as an unverified existence assumption.

```js
const assert=require("node:assert/strict");
const R=n=>Array.from({length:n},(_,i)=>i), mod=(n,m)=>(n%m+m)%m;
const bases=[
 [1,1,0,0,0,1,0,0,0,1,0,1,1,0,1,0,0,0,1,0,0,0,1],
 [1,0,1,1,0,1,1,0,0,1,1,1,1,1,1,0,0,1,1,0,1,1,0],
 [1,1,1,0,0,0,1,1,0,1,0,1,1,0,1,0,1,1,0,0,0,1,1],
 [1,1,1,0,1,1,1,0,1,0,0,0,0,0,0,1,0,1,1,1,0,1,1]
].map(x=>x.map(b=>2*b-1));
const Q=[[1,2,3,4],[-2,1,4,-3],[-3,-4,1,2],[-4,3,-2,1]];
const H=R(92).map(i=>R(92).map(j=>{
  const z=Q[Math.floor(i/23)][Math.floor(j/23)];
  return Math.sign(z)*bases[Math.abs(z)-1][mod(j-i,23)];
}));
for(const i of R(92))for(const j of R(92)){
 const dot=H[i].reduce((a,z,k)=>a+z*H[j][k],0);
 assert.equal(dot,i===j?92:0);
}
const A=H.map(r=>r.slice(1,90).map(x=>x*r[0]));
assert.equal(new Set(A.map(r=>r.join(","))).size,92);
for(const i of R(89)) {
 assert.equal(A.reduce((s,r)=>s+r[i],0),0);
 for(let j=i+1;j<89;j++)assert.equal(A.reduce((s,r)=>s+r[i]*r[j],0),0);
}
console.log("92 distinct masks; 89 balanced columns; 3,916 off-diagonal moments vanish.");
```
