# A Berggren twist cannot follow an edge unless it is −3

Use the orientation coordinate t=m/n, as in the [cross-ratio and orientation calculation](https://github.com/eliottcassidy2000/math/blob/f4ea8c70ff2e62d637aa3d130c6ef7267026e09e/research/berggren-cross-ratio-tetrahedral-specialization-at-five.md). Write Q(X,Y)=3X⁴−16X³Y+30X²Y²−32XY³+27Y⁴. At the parent and each child, a read on twist d means that −d times the corresponding homogeneous value of Q is a square. This is the normalized orientation only, not a claim that colliding projective ports are distinct. Keep the one-parent [mod-40 classification](https://github.com/eliottcassidy2000/math/blob/8eeaae71cee5b47ecb2c1dbf6cd0d39685ba22dc/research/berggren-orientation-local-twist-classification-mod40.md) and [prescribed-parent CRT construction](https://github.com/eliottcassidy2000/math/blob/b9b6371c7c5ff47e7401df9ae210b63ab5db1945/research/berggren-orientation-global-twists-with-prescribed-parent-cylinders.md) separate from this jointly held parent chart.

## First-edge obstruction

In X,Y coordinates the maps P,L,M,R are (X,Y), (X+2Y,Y), (2X+Y,X), (2X−Y,X). Set
```
G±(X,Y)=3(X²+Y²)² ± 8XY(X²−Y²).
Q∘L = Q∘R = G+,     Q∘M = G−.
|Res(Q,G+)| = 2²²·3⁶,
|Res(Q,G−)| = |Res(G+,G−)| = 2²⁰·3⁴.
```
The resultants are homogeneous Sylvester determinants; the descending coefficient rows are (3,−16,30,−32,27), (3,8,6,−8,3), and (3,−8,6,8,3). The identity Q∘L=Q∘R is over the integers, not just a split-sign or binary identity.

For a primitive projective parent the odd-prime divisors of different squarefree parts among Q,G+,G− can coincide only at 3. Indeed a shared prime would give a common projective root of the reductions of the two forms. At 2 their valuations are even, by the fixed local behavior of Q and the unimodular substitutions. All three squarefree parts are positive and each is 3 or 27 mod 40 by the one-parent classification (it applies to the twist given by its own value). Therefore if **any two of the three distinct orientation reads** can use the same squarefree twist on that parent at every completion, that twist is −3. Equivalently, for every other twist no admissible parent and even one of its children can both lift over Q, regardless of whether that twist has infinitely many isolated rational parents. The left and right child, in contrast, always give identical orientation values on the same primitive chart.

The same necessary condition holds for one common projective chart over each completion, with the chart allowed to vary by place: at any prime dividing d the two relevant values must both vanish modulo that prime. Conversely −3 passes this joint local-existence condition for all four reads: at the boundary chart (0,1) the corresponding values multiplied by three are (81,9,9,9), all nonzero squares, and the square condition is open in every completion. Thus a distinct nearby parent can be chosen at each place. This is not an admissible simultaneous rational parent. The collision-free rational question for −3 is left open. A direct consequence for the CRT construction: a fresh good prime can be forced into any *one named distinct* read by a simple root and a missed lift, but then it cannot occur in either other read. Different primes can be assigned independently by CRT. The two identical child reads cannot be targeted independently.

## Exact common ternary split density

In the projective residue measure at 3, all three distinct reads simultaneously split for twist −3 on exactly **3/16** of parents, before any finite-precision collision cutoff. For each form, a residue class modulo 27 is approved if its valuation below 3 is odd and its leading unit is 1 mod 3, blocked if that check fails, and unresolved if its value is 0 mod 27. There are 36 equal projective classes: [x:1] for x mod 27 and [1:3y] for y mod 9. They give six all-approved, two live classes with just one unresolved form, and 28 blocked. The form in an unresolved class has a simple root mod 3 because all three reduced binary forms are ±XY(Y²−X²). The fraction of its lifts passing is `(1/3)∑_{j≥0}3^(−2j)=3/8`, since the valuation begins at 3 and must stay odd and the leading sign must be positive. The density is (6+2·3/8)/36. Excluding the finite exact collision set does not change it; finite-depth near-collision exclusions have measure tending to zero. This density is neither that of the Fermat spine nor the frequency of rational points.

```js
const f=[[27,-32,30,-16,3],[3,-8,6,8,3],[3,8,6,-8,3]];
const q=(f,x,y)=>f.reduce((a,c,i)=>a+c*x**i*y**(4-i),0);
const status=n=>{if(n%27===0)return 2;let v=0;while(n%3===0){n/=3;v++}return v%2===1&&n%3===1?1:0};
const classes=[...Array.from({length:27},(_,x)=>[x,1]),...Array.from({length:9},(_,y)=>[1,3*y])];
let good=0,live=0,blocked=0;
for(const [x,y] of classes){const a=f.map(g=>status(q(g,x,y)));if(a.includes(0))blocked++;else if(a.includes(2)){if(a.filter(z=>z===2).length!==1)throw a;live++;}else good++;}
if([good,live,blocked].join()!=="6,2,28")throw [good,live,blocked];
```

## The same-address test on an actual Gilbreath collar

This is a separate restricted run screen, not a transport of twist primes. It combines [the exact mod-three three-lane reconstruction](https://github.com/eliottcassidy2000/math/blob/f7665fbd514d250b87c7f5c38691ae2b52fe50b4/research/gilbreath_mod3_depth_two_three_lane_inverse_sign_language.md) with the [short shifted Fermat probes](https://github.com/eliottcassidy2000/math/blob/f7665fbd514d250b87c7f5c38691ae2b52fe50b4/05-knowledge/results/fermat_gap_shift_patterns_short_windows_weil_20261210.md): marginal phase tests need not share an address.

Fix an odd modulus prime p and a window of rp consecutive primes, all above p, with half-gaps g. Suppose all second-fold residues are zero, so the first-fold values have a common residue c. Assume c≠0 and the actual first-fold signs form a word ε of period r on the window. Divide original prime residues by 2c mod p to get nonzero x_j satisfying x_(j+2)−2x_(j+1)+x_j=ε_j. Put a=x₀, b=x₁−x₀, E=Σ ε_j over a period, K₀=K₁=0, Δ²K=ε, and A=rE modulo p. For a phase j<r, put q_j=a+jb+K_j and T_j=rb+K_r+jE. Summing the second differences on one phase gives
 
    x_(j+hr) = q_j + hT_j + A·binom(h,2).
 
The window is free of zero residues **iff** each of these quadratics avoids zero on F_p.
 
- If A=0, all T_j must be zero and all q_j nonzero. For p not dividing r and E=0, this pins exactly one slope b=−K_r/r. A violation forces a divisible prime before the p-th period ends.
- If A≠0, all discriminants (T_j−A/2)²−2Aq_j must be nonsquares (not zero). For any b these are translates of the same affine function of a: subtracting j=0 cancels b, since 2jE·rb=2A·jb. So the only permissible initial residue must sit in the same intersection of translated nonsquares, independently of the slope after shifting the initial coordinate. Counting each phase separately cannot recover this intersection.

A two-phase alternating sign word with c≠0 thus forces b=−1/2 if ε starts at +1, and then only a and a−1/2 are visited. The result is necessary on actual consecutive primes and sufficient only to avoid the one modulus; it neither bounds runs with arbitrary actual signs nor treats c=0. Exact replay checked 43,518 pairs (a,b), primes 3,5,7,11,13 and all binary sign words of period below min(7,p).
