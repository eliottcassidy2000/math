# Fixed-depth Gilbreath supports need more than parity

[Euler's all-depth outer elimination](https://github.com/eliottcassidy2000/math/blob/f1dcacb944c82bf82c49dfef5004e3f14adccadb/research/euler-gilbreath-all-depth-center-elimination-and-fourth-overlay.md) computes an exact hull after fixing the center. The [two-row support test](https://github.com/eliottcassidy2000/math/blob/fdb5d8de9a9748852a433bf80f12661df3ca69ad/research/heraclitus-gilbreath-two-row-compressed-support-and-critical-wheel.md) shows that a hull can forget a missing height even with common-step boxes. There is a uniform support theorem for every fixed depth. Its modulus cannot in general be bounded independently of depth.

## Fixed stencil, finite interval-and-phase representation

For each fixed depth d, there exist computable finite constants C_d and L_d, depending only on depth, with this property. Give each top site a finite arithmetic-progression box of a common positive step M; optional screens at intermediate or final cells are also progressions of step M. The exact output set is a union of at most C_d progressions of step M L_d. Singleton pieces are allowed. The output description does not grow with the numerical width of the boxes, although this generic compiler may have very large constants and is not presented as a faster streaming wall algorithm.

To prove it, assign a sign to each comparison (zero permits either sign). This gives finitely many fixed stencils. In each stencil write each top value as r_i+M z_i with 0≤r_i<M. Every signed cell becomes M times a fixed integer linear form in z plus a constant calculated from the residues. Its sign constraint divides into a linear inequality in z after rounding its constant. A progression screen either has the wrong residue, rejecting that stencil, or gives two bounds on the linear form. No constraint now has a coefficient or divisibility modulus that depends on M. The apex in a surviving stencil has a fixed residue; introduce its normalized integer height h as an additional fixed linear equality. The existence of z is a fixed Presburger formula with h and all derived bounds as free parameters.

Apply [Cooper's quantifier elimination for integer linear arithmetic with constant divisibility](https://www21.in.tum.de/teaching/logik/SS16/Exercises/Cooper.pdf). Perform this on the fixed formula once, **before** substituting the numerical bounds. The resulting Boolean formula uses a finite list of linear inequalities and constant moduli. With the bounds substituted, every inequality in the single variable h changes truth at most once, and every divisibility atom has a period dividing the lcm of those constant moduli. Split the line at the inequality cut points and keep precisely the allowed residues in each interval. Taking an lcm across finitely many stencils yields one L_d and a constant total progression count. For each fixed d, evaluation after preprocessing needs only fixed-count integer operations on numbers of size polynomial in the input bit length. This is about a single exact screened stencil, not consistency of separately relaxed overlapping cones.

## Why the phase size must grow

Work with common step M. Allow only one top site j to vary over an arbitrarily long M-lattice interval. Use a positive increasing exponential background A·2^i and choose A large enough that every child difference still has the same sign over this whole interval; a perturbation of size Δ in a single top site changes any depth-k signed value by at most 2^k Δ, so a sufficiently large A suffices. The apex is then the ordinary signed d-th forward difference. Its dependence on site j has coefficient ±binom(d,j), so its exact support is an arbitrarily long progression of step M·binom(d,j). If binom(d,j) does not divide L_d, no progression of step M L_d can contribute even two consecutive points to this set while remaining a subset. A fixed number of singleton pieces cannot cover an arbitrarily long support. Hence every binomial coefficient in row d divides any universal L_d of the stated kind. In particular the normalized phase requirement is at least 2^d/(d+1).

This lower obstruction already matters at depth three: boxes {20}, {40,42,44,46}, {80}, {160} have exact support {20,26,32,38}, genuinely requiring stride six (step two times a ternary phase over a sufficiently long version of the same construction). Corners give the extrema but not the intermediate information.

## A missing height on actual-prime input boxes

The consecutive primes 5437, 5441, 5443, 5449, 5471 give half-gaps (2,1,3,11). Use the [coarse raw color rule](https://github.com/eliottcassidy2000/math/blob/73350853cc1d416ceea27f4428433baad86ec60e/research/weil-gilbreath-two-row-boxes-robust-wall-4096.md): keep 1 and 2 exact, otherwise retain the four-wide band and parity. The boxes are {2}, {1}, {3,5}, {11,13}, with exact depth-three support **{1,5,7}** and actual output 5. The odd hull also admits 3, but the shared inputs forbid it. So this is not merely a synthetic demonstration of parity loss. The missing height does not alone protect the left wall; the next test is whether these hole-bearing supports eliminate paths that a hull still allows.

```js
function f(a){while(a.length>1)a=a.slice(1).map((x,i)=>Math.abs(x-a[i]));return a[0];}
const prime=x=>{if(x<2)return false;for(let d=2;d*d<=x;d++)if(x%d===0)return false;return true};
const P=Array.from({length:35},(_,i)=>5437+i).filter(prime);
if(P.join()!=="5437,5441,5443,5449,5471")throw Error(P);
const G=P.slice(1).map((p,i)=>(p-P[i])/2);
const sets=[...new Set([3,5].flatMap(x=>[11,13].map(y=>f([2,1,x,y]))))].sort((a,b)=>a-b);
if(sets.join()!=="1,5,7"||f(G)!==5)throw Error(sets);
if([40,42,44,46].map(x=>f([20,x,80,160])).join()!=="20,26,32,38")throw Error("ternary stride");
```
