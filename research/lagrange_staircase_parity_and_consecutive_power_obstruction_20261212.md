# Staircase growth: a persistent alternating form and displaced power-sum roots

The same staircase growth has two different invariants. For the tournament, opposite signs on the arms make the new pair split integrally. For the consecutive power sums, opposite offsets cancel the even moments but leave a higher-odd-moment defect. Equal shell area does not force either invariant.

## Legs versus hypotenuse

Let D_n = {(i,j): i,j ≥ 0, i+j<n}. The two-step difference D_(n+2) minus D_n consists of diagonals of lengths n+1 and n+2. The complement of (1,1)+D_n in D_(n+2) instead consists of two arms of length n+2 sharing their origin. Both count 2n+3 cells. In the tournament chart of order N=n+1, these count the arcs added by two vertices: two sets of N spokes and one fresh arc. The shell cardinality alone does not tell us how the spokes are signed.

## Parity that survives every finite cutoff, but not the algebraic limit

Write S for the integer skew sign matrix (off-diagonal entries ±1). Adjoin p,q with opposite signs toward each old vertex, so B(x,p)=u(x), B(x,q)=−u(x), B(p,q)=ε=±1. Set q'=p+q and x'=x+εu(x)q' for every old basis vector. These integral shears are unimodular. Both B(x',p) and B(x',q') vanish, and B(x',y')=B(x,y). The enlarged form is integrally congruent to S plus the unimodular 2×2 block with upper-right entry ε. Thus all old nonunit Smith factors and the rational nullity persist; even Pfaffians persist up to sign. This uses the signed rule on the arms, not their cardinality. It extends the [center-deletion Rule 30 ledger](../05-knowledge/results/lagrange_rule30_cone_pfaffian_and_score_ledger_20261211.md) from the single-center seed to arbitrary tournament seeds and from a selected minor to the full form.

Independently of the growth rule, S mod 2 is J+I: even orders are nonsingular; odd orders have the unique all-ones null direction. Over Q, the odd form has corank one, since its determinant is zero and deleting any vertex gives an even determinant odd mod 2. A primitive integral odd kernel vector z consequently has every coordinate odd. Under the paired growth, its new coordinates in the kernel lift are both εu(z), which is odd. In particular the old kernel vector extended by two **zero** coordinates is not a kernel vector in the next stage.

This distinguishes exact cutoff parity from a limit invariant. In an infinite paired exhaustion, the alternating form on the vector space of finitely supported rational vectors has zero radical in **both** parity chains: an even prefix already detects every nonzero vector it contains; an odd prefix either detects it or its next pair detects it. A compatible list of finite kernel coordinates generally has infinite support and is not a vector in this space. Likewise fixed-order induced densities cannot separate even from odd prefixes if a limit exists: the probability that a sample of k vertices at order N+1 meets the new vertex is k/(N+1).

K₅ and K₃,₃ make a useful control pair without being asserted to be duals. On K₅, every vertex-deletion Pfaffian is odd (three matchings on the remaining four vertices). On K₃,₃ the skew form is [0 A; −Aᵀ 0], so the Pfaffian is ±det A; mod 2 the off-diagonal block is all ones, giving rank two, not full rank. Thus density of support matters, not just even versus odd order. Degree-two cycles give a planar control: with consistently cyclic arcs, Skew(C_N)x=0 says x_(i+1)=x_(i−1), so nullity is one for odd N and two for even N, over every field. The odd cycle C_(2r+1) has diameter r and fills the degree-two count 1+2r. Both parities of cycle can be drawn as unit-edge regular polygons, so this test is not by itself a Hadwiger–Nelson coloring obstruction. For a Collatz comparison the first task would be to specify an actual skew carrier and its signed attachment rule; parity of the underlying integers does not imply the opposed-arm hypothesis.

There is an arithmetic Hadwiger–Nelson bridge stronger than a visual analogy. In a real number field with a place over 2 of **odd ramification index** e, every unit step (x,y) has x+y in the local valuation ring with residue 1. If x,y are integral this follows by squaring in the residue field. Otherwise cancellation forces their valuations to agree, say to be −k<0. For a uniformizer π put X=π^k x and Y=π^k y, now both units. The two terms of (X+Y)²−2XY have distinct valuations (even and odd), so its valuation 2k forces v(X+Y)=k and 2k<e. Therefore x+y is integral and (x+y)²=1+2xy reduces to 1. Choose any binary linear functional on the residue field with value 1 at 1. On each coset of the subgroup where x+y is integral it sends every unit step to 1, giving a proper two-coloring. For Q this is the familiar primitive Pythagorean-triple parity: odd hypotenuse and opposite-parity legs. This adapts [Moorhouse’s odd-degree argument, Theorem 7.1](https://ericmoorhouse.org/pub/chromatic.pdf) by using a chosen functional instead of the residue trace, which can vanish at 1 in even residue degree. For example, it also applies to Q(√5), where 2 is unramified and the residue field is F₄. This is a subfield coloring, not a plane coloring.

## What remains of the consecutive blocks in higher powers

Let m≥1, let y be the middle (and last base on the longer side), and require integers y>m. For exponent r≥1 set
```
F_(r,m)(y) = y^r + Σ_(j=1)^m ((y−j)^r − (y+j)^r).
```
The involution j↔−j kills the even moments, **not** every moment. For r=1 and r=2 the only surviving odd moment is the first, so the consecutive blocks balance exactly at y=r m(m+1). Their first bases are m² and 2m²+m, respectively. This explains 1,4,9,… and 3,10,21,…, with no need to posit a higher-power analogue.

For r≥3 write L=r m(m+1), α=(r−1)(r−2)/(12r). Dividing F by y^(r−1), the positive solution satisfies
```
y = L + Σ_(odd s≥3) 2 binom(r,s) Σ_(j=1)^m j^s / y^(s−1).
```
The right side decreases in y>0 and exceeds y at L, so there is exactly one root in y>m, strictly above L. Put δ=y−L. The s=3 term equals α(L/y)² by the sum-of-cubes identity. The ratio of the next term to a present term of index s≥3 is at most
```
r² m² / ((s+1)(s+2)y²) ≤ 1 / (20(m+1)²).
```
In particular δ≤(80/79)α. With M=m(m+1), W=(m+1)², summing the geometric bound on the remaining terms and bounding (1+δ/L)^−2 from below by 1−2δ/L gives
```
α(1−1/(5M)) ≤ δ ≤ α·19W/(19W−1).
```
For the lower bound use 2δ/L ≤ (160/79)α/L < 1/(5M). The upper and lower bounds give |δ−α|<r/(60M). Now α=(r−3)/12+1/(6r) is never integral for r≥3, and its distance to the nearest integer is at least 1/(6r): if (r−3)/12 is integral the distance is exactly that; otherwise use 1/12−1/(6r) ≥ 1/(6r) for r≥4. Hence M≥r²/10 excludes an integer root. This proves for **each fixed r≥3** that any consecutive solution lies in an explicit finite width window, regardless of how large a starting base is allowed. The simpler bound δ≤(80/79)α<1 already excludes all 3≤r≤14 without computation.

[Felten and Müller-Stach](https://doi.org/10.4171/EM/284) prove the full all-exponent nonexistence theorem. Their proof also starts by reflection, then combines a real bound with 2-adic divisibility of the odd power sums (including a contradiction from the top surviving odd term). The argument here instead gives a quantitative location for the unique real root, with explicit distance from its limiting offset. The 1,296 evaluations below are only an independent regression check through r=256, not needed for the published theorem. Dividing out the common power of y in the reflected polynomial leaves a monic integer polynomial, so a rational pivot after scaling a rational arithmetic progression to step one would have to be integral too. None of this forbids nonconsecutive bases: for example 1³+3³+17³=13³+14³ and 1⁴+2⁴+5⁴+24⁴=11⁴+17⁴+22⁴. The looser family is genuinely a different problem.

### Exact replay (JavaScript)

```js
let checked = 0;
for (let r = 3n; r <= 256n; ++r) {
  const a = (r-1n)*(r-2n), d = 12n*r;
  for (let m = 1n; 10n*m*(m+1n) < r*r; ++m) {
    const M = m*(m+1n), W = (m+1n)**2n;
    const dl = d*5n*M, dh = d*(19n*W-1n);
    const lo = (a*(5n*M-1n)+dl-1n)/dl;
    const hi = a*19n*W/dh;
    for (let j = lo; j <= hi; ++j) {
      if (j === 0n) continue;
      const y = r*M+j;
      let v = y**r;
      for (let i = 1n; i <= m; ++i) v += (y-i)**r-(y+i)**r;
      ++checked;
      if (v === 0n) throw Error([r,m,y].join(","));
    }
  }
}
if (checked !== 1296) throw Error(String(checked));
```
