# Which negative-seam height maps split in the named cyclic register?

Combine [the common cyclic presentation](https://github.com/eliottcassidy2000/math/blob/6f6bbfa2df5c84e50b3bd1ef48290dec2787bf9f/research/koizumi-cycle-both-seams-full-integral-smith-law.md) with [the all-height Smith law](https://github.com/eliottcassidy2000/math/blob/31f14928f197b0ad31cb40971a77494c7aefd470/research/riemann-koizumi-negative-cycle-all-height-smith-law.md). Write the base length as 2m, d_n=gcd(m,n), S_d(t)=1+t+…+t^(d−1), and T_n=Z[t]/(t^m+1,S_n(t)). The even/odd split of the full layer-transfer register identifies each shore's cokernel type with the additive group of T_n. Here the maps are on the named cyclic register T_n, not arbitrary choices of Smith bases. At every height:
```
    T_n = F2[t]/S_(d_n)(t)       if v2(n) ≤ v2(m),
    T_n = Z[t]/(t^(d_n)+1)      if v2(n) > v2(m).
```
These are equal quotient presentations: in the first case the ideal of t^m+1,t^n−1 forces 2 and t^d−1 and the geometric sum reduces to S_d since n/d is odd. In the second case t^d+1 generates that binomial ideal, and divides the geometric sum exactly.

For r|s let a=d_r, b=d_s. The natural reduction T_s→T_r is always onto, since S_r divides S_s.

* **Both torsion.** As groups the new b−a bits always split. As F2[t]-modules they split iff v2(a)=v2(b) or a=1. Indeed for a nontrivial f=S_a dividing g=S_b, reduction F2[t]/g→F2[t]/f splits iff f and g/f are coprime. In characteristic 2, the roots other than 1 in the odd part of a carry multiplicity 2^v2(a), and the root 1 carries multiplicity 2^v2(a)−1. Growth of v2 therefore repeats every existing factor in g/f; no such growth leaves all old multiplicities unchanged. For example, at m=4, the map from height 4 down to 2 reduces F2[t]/((t+1)^3) to F2[t]/(t+1). Its groups split, but no cyclic-coordinate section exists.
* **Both free.** There is an additive section, since the target is free. A Z[t]-section exists only if a=b. The quotient of t^b+1 by t^a+1 reduces modulo t^a+1 to the positive odd integer b/a. A module section would force that quotient to be a unit modulo t^a+1, impossible for b/a>1 by reduction modulo a prime divisor of b/a. Thus inverse-height CRT need not split integrally, even with no torsion in either end.
* **Crossing to the free regime.** The larger source is free while the smaller target is (Z/2)^(a−1). Unless a=1 there is no additive section, hence no cyclic-coordinate section. In Smith coordinates the kernel inclusion into the source lattice has a−1 entries 2 and all other entries 1, and the index is 2^(a−1). The old order-two reads therefore survive as reductions of free coordinates, not as direct summands.

The splitting test for R[t]/(fg)→R[t]/f used here follows by writing a section of 1 as an element annihilated by f and congruent to 1 mod f. For R=Z or a field, annihilation forces it to be a multiple of g; hence precisely the image of g must be a unit. This is why the named-coordinate test is stronger than a dimension count or an additive splitting.
