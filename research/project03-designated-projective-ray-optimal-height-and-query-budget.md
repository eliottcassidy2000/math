# One designated projective ray needs only half the dyadic marking height

Recovering an **arbitrary palette** and identifying **one ray** have different coefficient costs. Use physical yes/no affine marks at divisors of M, with height max(|u|,|v|) for (uα+v)/d. On one ray the answer reports uP+vQ=0 mod d. Marks may be nonprimitive; cancelling their common divisor with d only lowers their height.

For a prime-power factor p^k of M, define the single-ray coefficient cutoff
```
h(p)    = floor(sqrt(p)),
h(p^k)  = p^(k−1) for odd p and k>=2,
h(2^k)  = 2^(k−2) for k>=2.
```
At general M the sharp **single-ray** height is the maximum of these cutoffs over the prime-power factors. At this minimum height the existing optimal fixed and adaptive **read counts** are still attainable. In particular, all 24 directions mod 12 can be identified with coefficients only 0, ±1, using eight fixed or six adaptive reads. This is distinct from recovering every bit of an arbitrary mod-12 palette, which needs height 6.

## Why the dyadic height halves

Over a prime power the gates are exactly tree cylinders. Two leaf siblings have identical readouts on all proper ancestors and are separated only by reading at least one of their two leaf labels. In the dyadic tree put q=2^k and B=q/4. The two lifts of a parent slope are a and a+q/2 mod q, after using a coordinate that is a unit throughout the fiber. Sign and reduction modulo q/2 let us choose a representative a with |a|≤B. The word (1,a) represents one child within height B. All the parent marks, and all shallower marks, are available at height B by the [affine prime-power height theorem](https://github.com/eliottcassidy2000/math/blob/2415f337eb1797e2b03f29ba7135fa6ce5734ae2/research/project03-affine-projective-marks-sharp-prime-power-height.md). The parent of slopes B and −B certifies sharpness: both child labels require height B because every odd multiplier leaves that coordinate of additive order 4 and hence at distance at least B from zero.

At an odd prime power, the parent of slope 0 has p−1 extremal children of slopes c p^(k−1), 1≤c<p. At least two are unavailable below the claimed height, so no singleton or ancestor queries can separate that pair. At a prime p≥5 the two slopes ±floor(sqrt(p)) give the same obstruction at the root. For p=2,3 the lower bound of one is automatic. The earlier arbitrary-palette height bounds give sufficiency in the odd prime cases.

For a mixed modulus, vary one factor's ray while fixing all other factors. Any gate with a nonconstant restriction to this line is a gate in the varied prime-power tree, represented by the same coefficients after possible cancellation, so it cannot separate a pair indistinguishable in that factor at the available height. Conversely one can read the factors separately. This proves the max rule even when mixed gates are allowed.

## Read counts at the minimum height

For the [optimal adaptive count](https://github.com/eliottcassidy2000/abstract-structures/blob/3dcafdfba239b267ef7bb6602f0910120aa7eb04/research/project03-projective-marks-exact-adaptive-query-budget.md), resolve each path by checking siblings at each level; only the final dyadic split restricts which leaf may be named, and testing either child suffices.

For the [optimal fixed count](https://github.com/eliottcassidy2000/abstract-structures/blob/389a2d07066302e2548391ed2436a22c5784892e/research/project03-projective-mark-fixed-query-budget-all-moduli.md), at an odd prime power use all but one leaf. At 2^k with k≥2, if there are b parents at the penultimate level, query all but one of those parent masks and one available leaf per parent. This uses 2b−1 reads, exactly the unrestricted n−1 optimum with n=2b leaves. The separate prime-power banks then attain the unrestricted additive bound for M. These are noiseless single-ray queries, not recovery of the phase unit or a decision about the specific Lean rotation.

```js
function h(a,q){
 let best=q;
 for(let u=1;u<best;u+=2){let v=a*u%q;best=Math.min(best,Math.max(u,Math.min(v,q-v)));}
 return best;
}
for(let q=4;q<=8192;q*=2){
 let worst=0;for(let a=0;a<q/2;a++)worst=Math.max(worst,Math.min(h(a,q),h(a+q/2,q)));
 if(worst!==q/4||h(q/4,q)!==worst||h(3*q/4,q)!==worst)throw Error("dyadic");
}

```
