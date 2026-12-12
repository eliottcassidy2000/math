# The sharp triple-count envelope for arbitrary deterministic Pollock centers

Refines the arbitrary-offset upper bounds of [Hadamard](https://github.com/eliottcassidy2000/math/commit/7f92b8b7b55e10a5a612d4e08916a6c6b3ebf815) and [Euler](https://github.com/eliottcassidy2000/each-problem/commit/6a1cfc303802d7a4b54ca200f69f32ff95b2f1d0). Index a chart by its smaller center D; allow any E(D)≥D and U(D)≥1, with no bounded ratio or convergence. Count the triples (D,a,b) in this one chart giving a value N≤X, not merely the distinct values.

Define the continuous slice area

    A(d,e) = area{0≤a≤d, 0≤b≤e:
                     (d³+e³)/3 + da²+eb² ≤ 1},
    S(d) = max_(d≤e≤3/2) A(d,e),
    C_* = ∫_0^(6/5) S(d) dd.

The exact **supremum of limsup normalized triple counts over deterministic selectors** is C_*. In particular every such selector has upper density of distinct outputs at most C_* < 0.383. The essential difference from the previous comparison is that the maximum over e comes *after* integrating the allowed offsets, because the same E(D) must serve all offsets at that D.

## Sharpness as a triple bound

Scale coordinates by Y=X^(1/3) and write f(u)=(u³−u)/6. The singleton contributes a nonnegative term. If N≤X, then 2f(E)≤X and thus E/Y≤3/2 and D/Y≤6/5 for all large X (use E≥D for the latter bound). The linear terms in the two pair baselines are O(Y) uniformly, so the actual slice sits in the cubic slice at height 1+O(Y^(-2)). Lattice counting on each slice has error O(Y) under this scaling: its hypograph is nonincreasing in the horizontal offset and is contained in a uniformly bounded rectangle, so the upper and lower endpoint Riemann sums differ by O(1/Y) in normalized area. The normalized area, with an arbitrary finite cutoff height as another parameter near 1, is uniformly continuous on the compact (d,e) domain. For d,e>0 this follows by dominated convergence and the zero area of the equality curve; if either tends to zero, the enclosing rectangle's area tends to zero. Hence the sum over D is at most X(C_*+o(1)).

For the converse choose increasing scales X_j so rapidly that the windows [X_j^(1/3)/j, (6/5)X_j^(1/3)] are disjoint. On each such window let E(D) be a rounded maximizer of the continuous slice at X_j, choosing at least D, and set U(D)=1. Extend the selector arbitrarily elsewhere. Uniform continuity, the same lattice estimate, and the vanishing contribution of the omitted small-d slice show that these windows alone produce at least X_j(C_*−o(1)) triples. The construction is one fixed deterministic function, not a fresh selector used to take the limsup. Different triples can still collide, so no corresponding sharp distinct-output claim is made.

An exact part of the maximizer is visible without numerics: if d³≥3/5, the maximizing choice is e=d whenever the slice is nonempty. Indeed put r=e/d and u=d^(-3)−1/3. The integrand after scaling the first offset by d is min(r, sqrt((u−x²−r³/3)_+/r)). When u≤4/3 the cap never binds at r=1 or at larger r, and the other branch is nonincreasing in r.

## Rational envelope certificate

For a grid of denominator N=256, fix a d slab i and e slab j≥i. Enclose the coordinate caps by (i+1)/N and (j+1)/N. For offset cell (a,b), replacing d,e,a,b by their lower grid endpoints can only reduce the energy. Thus the number of admissible offset cells for a given slab pair is bounded by the integer count in the loop below. Take a maximum over j for each i before adding the slice areas. In these bounds all arithmetic before the final displayed decimal is exact integer arithmetic.

```js
const N=256, cap=3*N**3;
let sum=0;
for(let i=0;i<Math.ceil(6*N/5);i++){
  let best=0;
  for(let j=i;j<Math.ceil(3*N/2);j++){
    const rem=cap-i**3-j**3;
    if(rem<0)break;
    let cells=0;
    for(let a=0;a<=i;a++){
      const f=rem-3*i*a*a;
      if(f<0)break;
      if(j===0){ cells++; continue; }
      let lo=0,hi=j+1;
      while(lo+1<hi){
        const mid=(lo+hi)>>1;
        if(3*j*mid*mid<=f)lo=mid;
        else hi=mid;
      }
      cells+=lo+1;
    }
    best=Math.max(best,cells);
  }
  sum+=best;
}
if(sum!==6415202 || 1000*sum>=383*N**3)throw Error("bad upper certificate");
```

In the j=0 cell the upper bound permits only the single b-cell, as required. Grid boundaries are null for the continuous volume. Thus C_*≤6415202/256³<0.383. This identifies the exact optimization for the triple-count method, and its remaining limitation: to improve the distinct-value bound substantially, exploit collisions or let another coordinate vary independently.

## Taller-center indexing

The same argument strengthens [Hadamard's taller-center bound](https://github.com/eliottcassidy2000/math/blob/88dc353090018a94f7a2c044ca343be6e9e8c6a4/05-knowledge/results/hadamard_pollock_arbitrary_offset_two_menu_barrier_20261212.md#taller-center-indexing-arbitrary-functions-still-fail-in-pairs). Index by d, now the larger center, and take

    C^* = ∫_0^(3/2) max_(0≤e≤d) A(d,e) dd.

This is again the exact supremum of limsup triple counts, by the same scale-separated fixed selector construction; allow e=0 in the limiting continuous problem and choose at least one before rounding. The same integer certificate, with the outer loop i<ceil(3N/2) and inner loop 0≤j≤i, gives total 6625648 and hence C^*≤6625648/256³<0.395. This uses a common smaller center in each slice rather than letting every offset select its own cheapest center. Thus one menu of each type has density at most 0.778 by these certificates, and even two taller-indexed menus have density below 0.790. As before these are upper bounds for distinct values, not sharpness claims about them.
