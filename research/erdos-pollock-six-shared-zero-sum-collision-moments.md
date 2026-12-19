# One more shared singleton bounds pair collisions, but not triple collisions

In the [six-shared-index zero-norm chart](https://github.com/eliottcassidy2000/math/blob/40c06f68a0639adb41c8ab0b008190913d12fc7f/research/erdos-pollock-shared-seven-sharp-joint-residue-coverage.md), fix the shared index sum at S=0 mod 7^k and draw the two free variables uniformly. Allow nonunit centers in this sampling model. The second normalized target-density moment tends to **99/49**. The third grows as **(4680/2401)k+O(1)**, and the maximum density grows as Θ(7^(k/3)). Thus the extra shared slot removes the divergent pair moment from [the five-index test](https://github.com/eliottcassidy2000/abstract-structures/blob/0162359ed49b6af0256a5c842c09f94cb67ac8bc/concepts/pollock-local-vs-global/shared-target-collision-moment-at-seven-and-nineteen.md), but does not make the target law uniformly flat.

**Exact homogeneous form.** Put u=(S−8a)/2 and v equal to half the difference of the two singleton indices. Then a=(S−2u)/8, not the mod-7 approximation S−2u. The tetrahedral target with Q=0 modulo the working modulus is
```
F(a)+(u³−u)/3+uv².
```
At fixed S this is not literally the homogeneous form u(v²−2u²) over Z_7. The calculation below therefore concerns the exactly centered **S=0** fiber, and also describes the homogeneous leading model suggested by the mod-7 equation. At S=0 the formula is exactly
```
(3/16)u³+uv² = u(v²+(3/16)u²).
```
Here −3/16 is a square unit in Z_7, so its two nonzero linear factors have distinct slopes. Its reduction has exactly the same primitive-output counts as u(v²−2u²).

**Scope clarification:** all the density and moment values in this note are conditional on the shared sum S being exactly zero modulo 7^k. No average over S is asserted. Thus this gives an explicit heavy fiber at all depths, not the full unconditioned collision law.

## The primitive partition

For uniform u,v mod 7^k write L_k(d)=7^k Pr(D=d) with D=(3/16)u³+uv². On inputs primitive mod 7, the gradient of D never vanishes: if u and v are both nonzero then the v derivative 2uv is a unit, and if either is zero the u derivative is a unit. The counts at the seven output digits b=0,1,…,6 are
```
N_b = (18,6,9,0,0,9,6).
```
For b=0 the three zero lines each contribute six primitive vectors. For nonzero b use w=v/u; u³ takes each sign three times, so w²=0,1,4 supplies the listed counts. The primitive part of the output density is A(b)=N_b/7 at all depths. The remaining cases have 7 dividing both u,v, so they have input probability 1/49 and the output gains three factors of 7. For k≥3 the exact distribution obeys
```
L_k(d)=A(d mod 7)+7·1_{7³|d} L_(k−3)(d/7³),    L_0(0)=1.
```

## Moments

Average the powers of L_k over uniform target residues mod 7^k; let E_j(k) denote the jth such moment. Since E_1(k)=1 and A(0)=18/7, the elementary binomial expansion gives
```
E_2(k) = 594/343 + (1/7) E_2(k−3),
E_3(k) = 8694/2401 + (54/49) E_2(k−3) + E_3(k−3).
```
This yields the values in the opening (conditionally on S=0), and the 1/7 contraction makes the error in the third-moment slope summable. At d=0 the exact recursion for L multiplies the preceding value by 7 and adds 18/7; hence the maximum has order 7^(k/3). More generally at output valuation h<k, L_k is O(7^(h/3)) by iteration, and is bounded below by a constant times 7^(h/3) for h≥3, since the preceding layer already falls in residue zero. So for every fixed real q≥1, the conditional qth moment stays bounded for q<3, grows linearly at q=3, and has order 7^(k(q/3−1)) for q>3.

The two different recurrence scales come directly from the two free input coordinates and cubic homogeneity. This is a conditional local moment law, not an integer-height or target-coverage argument.
