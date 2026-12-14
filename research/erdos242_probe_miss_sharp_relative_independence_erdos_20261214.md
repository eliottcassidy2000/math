# Sharp relative independence bounds for monotone Erdős–Straus probe misses

**PROVED in the fixed-phase CRT law.** Fix distinct odd offsets \(q_i\equiv3\bmod4\), a reduced input phase fixing each row's certificate targets, and a finite bank of fresh odd primes \(\ell\) not dividing the fixed phase modulus. The \(\ell\)-coordinate supplies \(v_\ell(p+q_i)\) to row i. Let \(E_i\) be any decreasing event of the valuation readings in row i (for instance, its monotone certificate misses). Compare the true common-input law \(P\) with independent row laws having these same marginal distributions.

For a given \(\ell\), remove rows with \(\ell\mid q_i\) (their valuation always vanishes). Let \(g_\ell\) be the number of distinct remaining nonzero offset residues modulo \(\ell\). Then
\[
 \left(\prod_\ell\frac{1-g_\ell/(\ell-1)}{(1-1/(\ell-1))^{g_\ell}}\right)
 \prod_i P(E_i)\ \le\ P\!\left(\bigcap_i E_i\right)
 \ \le\ \left(\prod_\ell U_\ell\right)\prod_i P(E_i).
\]
The lower multiplier is exact, even allowing collisions. The upper multiplier \(U_\ell\) is an exact finite threshold maximum described below; in the collision-free case \(U_\ell=1\). Both bounds are optimal simultaneously over all choices of decreasing row events. This sharpens the [far-wheel occupancy upper bound](https://github.com/eliottcassidy2000/math/commit/12598cc3d3e7e990d8c8b6a52a6956e38d3aa7fd) while retaining the [finite residue-tree register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/README.md) needed for actual collisions.

## One prime and a product replacement

Hold every other coordinate fixed. In row i the nonempty slice of \(E_i\) is a valuation threshold \(v_\ell(p+q_i)<e_i\) with \(e_i\in\{1,2,\ldots,\infty\}\). If a slice is empty, both local probabilities vanish. A finite excluded cylinder is \(p\equiv-q_i\bmod\ell^{e_i}\), of unit-Haar mass \(b_i=1/((\ell-1)\ell^{e_i-1})\); set \(b_i=0\) for \(e_i=\infty\). Cylinders are nested or disjoint, and equal cylinders count once in the union. Write \(B_g\) for the total mass of maximal distinct cylinders in coarse residue group g. The ratio of common-input to independent local probabilities is exactly
\[
 \frac{1-\sum_g B_g}{\prod_i(1-b_i)}.
\]

To minimize, first drop the redundant contained exclusions; this increases the denominator without changing the numerator. Within group g the remaining disjoint exclusions have product of individual avoidances at least \(1-B_g\). The ratio is therefore at least \((1-\sum B_g)/\prod_g(1-B_g)\). This decreases in each \(B_g\), so the minimum is reached by one full residue cylinder per live group, namely \(B_g=1/(\ell-1)\). For a collision-free layer this expression also proves the upper bound 1, by the elementary product inequality \(\prod(1-b_i)\ge1-\sum b_i\).

For exact maximization in a collision layer, take
\[
 D_\ell=1+\max_{i\ne j}v_\ell(q_i-q_j)
\]
on live rows, using 1 if there are fewer than two. Thresholds through \(D_\ell\), together with \(\infty\), suffice. Above \(D_\ell\), a finite cylinder is either inside a shallower cylinder or is disjoint from every other cylinder, and that status does not change with its depth. In the contained case the ratio increases with \(b_i\), and in the disjoint case it decreases with \(b_i\). Thus the extremum may be pushed to \(e_i=D_\ell\) or \(\infty\), one coordinate at a time. Maximizing the displayed finite ratio defines \(U_\ell\).

The local inequalities hold for every choice of other layers. Replace prime coordinates one at a time by independent-row versions, which leaves all marginals unchanged, and multiply the inequalities. Global equality at either end is attained by making each row event the conjunction of its single-prime extremizing thresholds. Optimality is over arbitrary decreasing events, not necessarily over the narrower family of arithmetic decomposition certificates. For finite probe banks the Haar law is the limit of fixed-modulus prime densities, first truncating valuations and then removing the truncation; no uniform prime equidistribution in a growing CRT modulus is asserted.

## The error from omitting very distant dependence

For fixed k rows and all probes \(\ell>Z\) with distinct nonzero residues, the lower multiplier has logarithm
\[
 -\binom{k}{2}\sum_{\ell>Z}\frac1{(\ell-1)^2}
  +O_k\!\left(\sum_{\ell>Z}\ell^{-3}\right).
\]
For the full prime tail this is \(-(\binom{k}{2}+o(1))/(Z\log Z)\) by partial summation and the prime number theorem. For any sub-bank in the tail, the ratio is at least that full-tail multiplier and at most 1. This is a **relative** estimate, even if the product of marginal miss probabilities is very small. The full-tail statement describes the sharp limiting bounds for finite sub-banks; it is not a ratio of two zero probabilities at an infinite conjunction.

At probe 5 with offsets 3,7,23, the exact local multipliers are \(8/9\) and \(4/3\). The minimum uses one row from each of the two coarse residue groups. The maximum constrains only the two coincident rows 3 and 23; imposing the third row's no-hit constraint would give the smaller ratio \(32/27\).

### Exact finite replay of the three-row example

~~~js
const a=[3,7,23],p=5,Q=25;
let lo=Infinity,hi=-Infinity;
for(const e0 of [1,2,Infinity])for(const e1 of [1,2,Infinity])for(const e2 of [1,2,Infinity]){
 const E=[e0,e1,e2],m=[0,0,0];let joint=0;
 for(let b=1;b<Q;b++)if(b%p){
  let good=true;for(let i=0;i<3;i++){
   const ok=E[i]===Infinity||(b+a[i])%p**E[i]!==0;
   m[i]+=+ok;good&&=ok;
  }
  joint+=+good;
 }
 const ratio=joint*20**2/(m[0]*m[1]*m[2]);
 lo=Math.min(lo,ratio);hi=Math.max(hi,ratio);
}
if(lo!==8/9||hi!==4/3)throw Error([lo,hi]);
~~~
