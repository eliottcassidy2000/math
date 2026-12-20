# Marked Paley neighborhoods recover elliptic Frobenius, and triples can miss a fourth trace

This complements the archive's [odd-subgroup elliptic tournaments](https://github.com/eliottcassidy2000/math/blob/0e919eb5b9ed1a76c58b4cc48e40cf30830752c1/05-knowledge/results/nim39_fraction_dynamics_20261210/ELLIPTIC-ODD-TOURNAMENTS.md): there points of an elliptic curve are vertices, whereas here the vertices are field elements and a *marked arc profile* recovers the curve's point count.

Let q be an odd prime power, χ its quadratic character extended by χ(0)=0. For q≡3 mod 4 the Paley tournament has an arc a→x exactly when χ(x−a)=1. For an ordered mark set A=(a_0,…,a_(k−1)), let N_A(ε) count exterior vertices x with χ(x−a_i)=ε_i. For nonempty S of mark indices define C_S:y²=∏_(i∈S)(x−a_i), with its smooth projective completion, and t_S=q+1−#C_S(F_q). Then
```
Σ_ε N_A(ε) ∏_(i∈S) ε_i
 = 1−ν∞−t_S − Σ_(j∉S) ∏_(i∈S) χ(a_j−a_i),
ν∞ = 1 if |S| is odd, 2 if |S| is even.
```
Indeed, the left side sums the product character over exterior vertices. Each affine fiber of the curve has 1+χ(product) rational points; the points over infinity are as written because the product is monic. At a marked vertex in S the full-field summand is zero; the other marked vertices supply the displayed correction, inferred entirely from the induced marked tournament. The empty coefficient is q−k. Walsh inversion now recovers every bin from the marked arcs and traces, and the inverse read recovers those traces from the bins.

For three marks, if C_out and C_in count common out- and common in-neighbors among exterior vertices, t=4(C_in−C_out). In the two indicator expansions the linear terms sum to zero: each pair of marked vertices contributes opposite signs. Quadratic terms cancel in the difference, and the cubic term gives the trace. More precisely 8 C_out=q−7−t for a transitive triad and q−3−t for a directed cycle: each full-field quadratic sum is −1, and the three marked corrections sum to +1 in the transitive case and −3 in the cyclic case. In particular the two triad types distinguish whether the split cubic's number of points is 0 or 4 mod 8. With four marks, there are instead **five elliptic traces**, four cubic and one quartic.

**Exact loss witness over F_79.** A=(0,1,3,42), B=(0,1,3,18). In edge order 01,02,03,12,13,23, both orientations have signs (+,−,+,+,−,−). In subset order 012,013,023,123 both have cubic traces (−4,8,12,−8). Yet the monic quartics have traces +16 and −16 (64 and 96 projective points), respectively. Every three-coordinate marginal of their exterior bins is identical, not just the four separate cubic traces. In binary mask order, with bit i set iff a_i→x, the bins are
```
A: 4 4 7 4 6 4 2 7 5 5 3 5 4 5 7 3
B: 6 2 5 6 4 6 4 5 3 7 5 3 6 3 5 5
```
Their difference is −2 times the full four-coordinate sign character. This is a finite arithmetic counterexample to recovery from all proper marginals. At five marks the first new full coefficient is instead a genus-two trace.

## What this rewrites in the linked BSD manuscript

The alphaXiv PDF endpoint did not open, so inspect the [authors' pinned LaTeX manuscript](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L260-L327) and its [proof sketch](https://github.com/openai/math/blob/82134501e62799757b9ca899d24403885c3dd1bf/preprints/The-rank-conjecture-of-Birch-and-Swinnerton-Dyer-for-elliptic-curves-over-Q-December-19-2026/build/main.tex#L430-L504). In their explicit-formula input the good-prime coefficient is A(p^j)=1+p^j−#E(F_(p^j)), with triangular weight T−j log p. The source's function-field example gets that trace from fiber-orthogonal Frobenius-graph intersections; its claimed global rank argument additionally uses height and restriction comparisons and a rationality/independence argument in the converse. A local tournament census supplies the same input coefficients, not those global comparisons. The manuscript claims rank equality, not the general leading coefficient; this note does not independently certify the manuscript.

There is an exact two-shore version that avoids both split-root and q≡3 mod 4 restrictions. At an odd good prime power q write a monic model y²=f(x). Use one marked vertex for each monic irreducible factor g of f over F_q and one vertex per x with f(x)≠0. Across the shores orient g→x for χ(g(x))=1, and otherwise x→g. Complete within shores arbitrarily if a full tournament is desired. The product of cross-arc signs at x is χ(f(x)); the omitted positions contribute zero. Equivalently, g(x) is the norm of x−a for any root a of g in its residue field. Thus the cross-shore parity rewrites A(q) even for nonsplit f and even extension degree. At odd good p it can also be read once at p and extended by the usual degree-two Frobenius recurrence. This preserves a local Euler factor and hence its contribution to the manuscript's weighted sum. It supplies no vanishing or height estimate and no rational points.

## Minimal witness replay (JavaScript)

```js
const p=79, A=[0,1,3,42], B=[0,1,3,18];
const chi=Array(p).fill(-1); chi[0]=0;
for(let y=1;y<p;y++) chi[y*y%p]=1;
const s=(x,a)=>chi[(x-a+p)%p];
const trace=A=>1-(A.length%2?1:2)-Array.from({length:p},(_,x)=>
  A.reduce((u,a)=>u*s(x,a),1)).reduce((u,v)=>u+v,0);
const bin=A=>{const n=Array(16).fill(0);
 for(let x=0;x<p;x++) if(!A.includes(x))
  n[A.reduce((m,a,i)=>m+((s(x,a)===1?1:0)<<i),0)]++;
 return n;};
for(const X of [A,B]) console.log(X, [3,2,1,0].map(j=>trace(X.filter((_,i)=>i!==j))),trace(X),bin(X));
```
