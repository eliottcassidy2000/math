# Finite-height target collisions are a sum–difference lattice rectangle

This combines the [composite marked-lane distance theorem](https://github.com/eliottcassidy2000/math/blob/8d4f6f626ab7762f872844e765383cdb6080ee48/research/collatz-reflective-clocks-arbitrary-target-distance.md) with the [first depth-14 positive witness](https://github.com/eliottcassidy2000/math/blob/33476314f752b050fc7703a9f4f3a5953eb17aab/research/collatz-depth14-double-reflection-smallest-positive-witness.md). In particular, there is a closed minimum-height formula for any prescribed collection of direct and reflected equalities. It is not necessary to enumerate differences up to the cap or find a small representative of each exponent independently.

Restrict to e,f≡r mod B, and also require e≡f mod A (optional first-digit agreement, with A=1 if absent). Choose a set I of clocks required to agree directly and a disjoint set J required to agree by reflection, with optional equality elsewhere. Require the target residues mod T to differ. Put D=lcm(B,A,L_i for i∈I). For each η∈{0,1}, solve the CRT system for the sum S:
```
S=2r+η B mod 2B,
S=c_j mod L_j for every j∈J.
```
Drop inconsistent branches. In a consistent branch write S=s mod M. A positive difference Δ=f−e must be a multiple of D with Δ/B≡η mod 2 and T not dividing Δ. If η=0 put d=lcm(D,2B) and let Δ range over positive multiples of d. If η=1 require D/B odd, put d=D and let Δ range over odd positive multiples of d. In either case, if T|d there is no pair; otherwise d itself is the smallest allowed difference.

Write r₊ for the least positive number in the lane. At a fixed allowed Δ the positivity fence is S≥2r₊+Δ. Thus the least possible larger exponent occurs at Δ=d, because both Δ and the least S above the fence are nondecreasing in Δ. Its exact value is
```
(s + M ceil((2r₊+d−s)/M) + d)/2.
```
Take the smaller valid parity branch. This covers exact bank aliases by partitioning all rows into I and J, and witnesses with at most a prescribed weighted number of mismatches by requiring only the corresponding total weight of I∪J. Overlaps between the branches do not affect the minimum; summing their counts without disjointing the cases would be incorrect.

For one fixed direct/reflection assignment, the finite total in a cap H can be computed by summing over the valid progression of S in [2r₊+d,2H−d]. Let U=floor(min(S−2r₊,2H−S)/d), and t=T/gcd(T,d). In the even branch the number of differences is U−floor(U/t). In the odd branch it is ceil(U/2), minus ceil(floor(U/t)/2) if t is odd. The two parity counts are disjoint. This proof preserves the named lane at both endpoints, as in the [marked overlap gluing atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md); compatibility gives a progression, while the height gives a monotone fence.

## Depth-14 replay

Use B=3,r=1,A=3¹³,T=3¹⁴, I empty, the two clocks from the cited example in J, s=15932852404804091 and M=23979530853264645 before imposing parity. The least sum is odd and yields d=3¹³; the larger exponent is (s+3¹³)/2=7966426203199207. The next compatible sum is even and much larger. The even branch has d=2·3¹³, not merely a copy of the odd branch. This is an exponent-address result, not a theorem about positive Collatz seeds.
