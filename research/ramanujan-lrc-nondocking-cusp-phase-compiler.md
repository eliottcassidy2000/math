# Bounded-dimensional compiler for nondocking common-factor runner tails

The [all-height cusp docking test](https://github.com/eliottcassidy2000/each-problem/commit/d53289c815fbe48de7a96a93b959adb01026e003) treats AP(q−1) plus tails hL, q|L. It leaves nondocking first-tooth choices. The common-factor structure admits an exact phase compiler that never enumerates the L-scale teeth of the entire board.

## Global compiler

Let f(t)=min_(1≤j<q)||jt||, and R be the finite positive multiplier set containing 1. Write z=Lt mod1. Each affine segment [a,b] of f is f(t)=u t+w, with rational endpoints and integral slope. At fixed z, the t in this segment with that phase are t=(k+z)/L for integer k. If u>0 the best feasible t has k=floor(Lb−z); if u<0 choose k=ceil(La−z). A zero slope may use either. As z ranges through [0,1], these formulas have at most two values of k, partitioning phase into at most two intervals. Retain the feasibility inequality a≤(k+z)/L≤b. For each such fixed k, maximize m subject to
  m≤u(k+z)/L+w,
  j_h+m≤h z≤j_h+1−m (h∈R),
  0≤m≤1/2, z in its retained interval,
with j_h integral. This is a mixed affine integer program with just |R| integer coordinates plus two continuous coordinates, independent of L. Its finite union over the core's affine pieces solves the **global** maximum exactly, not only the high cusp sector. The finite core pieces come from the tents of the first q−1 speeds and their pair intersections; their number depends on q, not the tail magnitudes or L. When the integers are fixed, the remaining two-dimensional optimization is an exact rational polygon.

## High-sector simplification

If m>1/(q+1), the earlier cusp lemma gives t=a/q±z/L with 0≤z<L/[q(q+1)] and f(t)≤1/q−z/L. Because q|L the tails depend only on z mod1. Replace z by z'=||z||≤z and select t'=(q−1)/q+z'/L. The earlier linear guard gives f(t')=1/q−z'/L or at least that value; all tail distances are unchanged. Thus a high optimum **always** has a representative on the first L-tooth z'∈[0,1/2], even when the original witness used a later tooth. This removes the need to retain multiple first-owner branches in the high sector; the other owners still have their separate named integer teeth.

## A second exact cusp cap when tail multiplier q is present

Assume R contains 1 and q, L>q+2, q|L. Then the exact upper cap is now
   M ≤ C₂=(L−1)/(qL+1) >1/(q+1).
Equality is obtained for R={1,q}, and for R={1,q,q+1} whenever q≥4. The maximizing witness is
   z*= (q+1)L/[q(qL+1)],     t*=(q−1)/q + z*/L.
It is to the RIGHT of the original docking position: this is a genuine next tooth of the q tail.

Proof: in the high sector use the first-tooth reduction. If m>C₂ (or m=C₂) then z≥m>1/(q+1). If z≤1/q, the q-tail distance is at most 1−qz≤1−qm<m, impossible. Thus z>1/q. For z≤z*, the q-tail distance is at most qz−1; for z≥z* the core is at most 1/q−z/L. These affine lines intersect at z* and C₂, establishing the upper bound and equality condition. At z*, both the q tail and core attain C₂; the multiplier 1 is safe since z*>C₂. For q≥4, (q+1)z*−1 lies in [C₂,1−C₂] by the two exact inequalities below. Any extra multiplier h docks at this new cap if and only if its residue h(q+1)L modulo q(qL+1) is between q(L−1) and q(qL+1)−q(L−1). This follows from requiring ||h z*||≥C₂; necessity follows from uniqueness of the bound's first-tooth crossing. No lower bound is given for R failing this second docking test.

For q=9,L=360360, R={1,9,10}, the original cap does not dock, but the exact second cap is 360359/3243241≈0.1111107685, not the original 40040/360361. The witness z*=3603600/29189169 is on the next q-tail tooth. All claims in this example concern a common-factor board, not unrestricted LRC.

Exact arithmetic controls:
```js
let count=0;
for(let q=4n;q<=30n;q++)for(let j=2n;j<=30n;j++){
 let L=q*j;if(L<=q+2n)continue;
 const D=q*(q*L+1n), Z=(q+1n)*L,C=q*(L-1n);
 // unit, q, q+1 at the maximizing phase, scaled by D
 for(const h of [1n,q,q+1n]){const a=h*Z%D;if(a<C||D-a<C)throw Error([q,L,h]);count++;}
 // core cusp line 1/q-z/L
 if(D*L/q-Z!==C*L)throw Error("core");
}
if(count!==2349)throw Error(count);
```
Archive lenses: [summand graph pinch](https://github.com/eliottcassidy2000/math/commit/5e6fe612dc5c7dcef74ff92b35b6058e3d62c629), [multi-far owner Asano lens](https://github.com/eliottcassidy2000/math/commit/c2e04380d9327cd6ad13819c29205175ed01e76d), and [phase folding with actual named translations](https://github.com/eliottcassidy2000/math/blob/62682b60208cd149fdf264909d779531bd90ad30/research/ramanujan-lrc-additive-phase-fold-discrepancy.md). The compiler is exact because common-factor phases are shared, not because isolated first shadows suffice. The number of integer variables tracks actual tail count.
