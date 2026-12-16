# The hidden Mondrian fold is already rigid on the intended integer grid at p²

The [area Jacobian census](https://github.com/eliottcassidy2000/each-problem/blob/cbcf04b1ac695dec19db0eea7eab3d0245b88cca/mondrian/forty-two-piece-jacobian-index-and-hidden-prime-folds.md) gives corank one at p=428251 and 807187. The [local two-branch result](https://github.com/eliottcassidy2000/math/blob/1de836e6b25ae828cec3f8894f1a786706d22be5/research/mondrian-hidden-prime-folds-all-digits-and-two-local-layouts.md) shows that both branches really do lift p-adically. Nevertheless **either prime alone, through p², already rules out every other bounded integer seam vector in the original residue ball**. Only three coordinates are needed for the box check. No real-uniqueness argument, quadratic lifting test, or CRT between the two primes is needed for this stronger bounded statement.

## The modular fiber is a line, but the line misses the box

Let z be the published integer seam vector in [the side-N witness](https://github.com/skyho0526/perfect-mondrian-partition/blob/17e4caa35884f07043b6e4f767c47334f754e091/PerfectMondrian/Final.lean), N=1,366,041,600. Suppose z' is any integer vector with every coordinate in [0,N], z'≡z mod p coordinatewise, and the 41 retained areas agree mod p². Write z'−z=pv'. The Taylor expansion of each bilinear area gives
```
J₀ v' = 0 mod p.
```
As the Jacobian has corank one, v'=t v mod p, where v is its right kernel vector with last entry one. For t=0, z'≡z mod p², and p²>N forces z'=z. For t≠0, a necessary check at each coordinate j is that the least nonnegative residue of z_j+p(t v_j mod p) mod p² is at most N. This check alone eliminates all nonzero t.

In the first three seam coordinates (in insertion order, not sorted by numerical coordinate) z=(62092800,180633600,124185600). The corresponding right-kernel entries and survivor counts are:
```
p         v₁      v₂      v₃      after coord 1, 2, 3 (nonzero t only)
428251    83748   375090  237417   3188, 23, 0
807187    702929   51714     280   1691,  3, 0
```
The right-kernel entries follow by row reduction of the area Jacobian with the last area row deleted, using the seam incidence order from the census. The first-coordinate check already shows why counting unbounded residue classes greatly overstates the feasible lifts on this grid.

For the named second branches, the last seam coordinate alone gives a simpler but weaker exclusion. With t=272674 and 626378, respectively, the least possible absolute movements in that coordinate are p·min(t,p−t)=66,626,005,827 and 145,946,674,283. Both exceed N. The three-coordinate certificate additionally excludes all nonzero mod-p² parameters, including those that would fail the full p-adic lift anyway.

## Exact box replay
```javascript
const N=1366041600,Z=[62092800,180633600,124185600];
for(const [p,V,count]of [
 [428251,[83748,375090,237417],[3188,23,0]],
 [807187,[702929,51714,280],[1691,3,0]]
]){
 let L=Array.from({length:p-1},(_,j)=>j+1);
 for(let j=0;j<3;j++){
  L=L.filter(t=>(Z[j]+p*((t*V[j])%p))%(p*p)<=N);
  if(L.length!==count[j])throw Error([p,j,L.length]);
 }
}
```
All products in this replay are exact JS integers below 2^53. The argument only fixes area readings and the initial seam congruence ball; it does not exclude other registers or integer seam vectors outside that ball, and does not imply P versus NP. It is a concrete finite comparison between the local fold, the rational box used by the [global reconstruction algorithm](https://github.com/eliottcassidy2000/math/blob/c09087fab88d462b3a3bb7e43e02e031dcb1f72a/research/mondrian-specified-seams-polynomial-exact-integer-realization.md), and the [bounded-height CRT observer](https://github.com/eliottcassidy2000/math/blob/da8a7aef8907bddd0151c92ea8406e793e9f6316/research/gilbreath-wheel-sign-recovery-one-lie-and-upgrade-budget.md).
