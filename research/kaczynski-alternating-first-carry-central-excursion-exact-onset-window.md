# First excess: exact central-word onset by a sparse carry-excursion expansion

2026-12-23. The earlier [all-radix threshold](https://github.com/eliottcassidy2000/math/commit/bf14cca6889ad0c51d07932da1bc58362377dd24) settles the first increase at m=2b−1 for r>=2, and the [eventual parity locations](https://github.com/eliottcassidy2000/math/commit/b9332dfa2d394964d4a51384f42174f0015ea5fb) plus [logarithmic sufficient onset](https://github.com/eliottcassidy2000/math/commit/d69689ea6d8fef6649270efdae32a5c8bbc76b56) settle large m. Here is a different partial bridge: a provable first-excess location theorem for the central-word sector and a sufficient range for the full sector.

Let m=2b−1,b>=4, r>=2, C=binom(m,b−1)=binom(m,b), alpha=(b−1)/(b+1), L=2b−1. Call a residue central if it is represented by a vector k_i∈{b−1,b}. These 2^r vectors give distinct residues modulo b^r+1 by leading-digit dominance. Extend the k-word antiperiodically by k_(i+r)=m−k_i and let D count equal adjacent values in the first r positions, including the reflected boundary.

## A carry expansion at the first excess

Every alternative vector k'_i for the same residue has a unique integer carry path
```
k'_i=k_i+b e_(i+1)−e_i,  e_r=−e_0.
```
Since |k'_i−k_i|<=b, the boundary carry has magnitude <=1 (the absolute weighted sum is <2(b^r+1)); each intermediate carry remains in {-1,0,1}. A direct transition between −1 and +1 is impossible at central k_i. Thus nonzero states are signed excursions surrounded by zeros, with signs transported antiperiodically. An all-nonzero orbit cannot close. For any proper subset of nonzero state positions the excursions, if legal, have uniquely forced signs: the opening sign is forced by whether the corresponding central k_i equals b−1 or b.

Let q count nonzero states. Every step entering a nonzero state contributes a binomial coefficient at most L (opening weight one; staying weight either one or L). Every step entering zero has coefficient <=C. Therefore each path weight is <=C^(r-q)L^q, and at most binom(r,q) paths occur at fixed q.

The zero path has weight C^r. A single nonzero state gives one forced excursion with opening weight 1 and closing weight C if the two adjacent central types differ, alpha C if they agree (with the actual reflected boundary at i=r). Consequently the EXACT leading expansion is
```
F(k)=C^r + C^(r−1)[r−(1−alpha)D] + E(k),
0<=E(k)<=C^r[(1+L/C)^r−1−r L/C].
```
This uses actual carry paths, not a Gaussian or Fourier approximation. The parity constraint is D≡r−1 mod2, so the smallest D is zero for odd r and one for even r. All such optimal-sign patterns are tied by the reflected digit rotation. Any other central pattern loses at least 2(1−alpha)C^(r−1) in its one-excursion term. Thus the eventual-location patterns already maximize at the first excess among the central words if
```
C[(1+L/C)^r−1−r L/C]< 4/(b+1).
```
A useful sufficient form is r² L² exp(rL/C)/(2C)<4/(b+1). For b=10 this certifies every r<=13 inside the central sector, with no convolution census. The inequality is very conservative at small b and grows exponentially in b.

## Excluding noncentral residues in an explicit large-radix range

Use the canonical target digits and the absolute carry path c_r=−c_0. All paths stay in the five-state set {-2,-1,0,1,2}: the initial quotient has magnitude <=2 and recurrence stays in this set for b>=4,m=2b−1, even when representing residue B=b^r by d_0=−1. Each row has at most two possible transitions (their binomial weights correspond to k-values separated by b). Choose a highest-weight main transition, taking the nearest integer carry that puts k closest to m/2, with a consistent tie rule. As the input carry increases the main choice is nondecreasing. Hence the product of these main maps has at most one antiperiodic fixed path. If the residue has no central vector, the weight of that path is at most alpha C^r.

Every other path takes at least one secondary transition. The largest possible lesser weight among the two k-values separated by b is
```
S=binom(2b−1,floor((b−1)/2)).
```
Every row's total is at most C+1 (central pair with the extra edge binomial) for the even radices where this exact binomial residue maximum holds; alternatively and uniformly use A_b(m), the exact maximal mod-b binomial sum from the all-radix theorem. For any fixed initial carry, the total contribution of paths using a secondary at any step is <=r S A_b(m)^(r−1), by summing over its first specified location and the row-sum bound before/after it. There are at most five initial carry states. Hence for a noncentral target
```
F(t)<=alpha C^r+5r S A_b(m)^(r−1).
```
Whenever 5r(S/C)(A_b(m)/C)^(r−1)<2/(b+1), all noncentral targets lose to even the central zero path. Combined with the preceding central criterion, this proves the full eventual parity location already at first excess for a sufficient explicit range growing exponentially with b. Example b=20 suffices for r=2..5 with these conservative tests (check the two displayed rational inequalities). It does not resolve the exact first-excess conjecture at all b,r.

## Archive mechanisms
- [Odd sliding clock dilute conditioned Poisson](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/kaczynski_odd_sliding_clock_dilute_conditioned_poisson_20261211.md): the defect arity is constrained by the actual boundary, even in a dilute regime. Here D has the literal antiperiodic parity and the first excursion expansion respects it.
- [Golay excursion depth versus carry](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/euler_golay_excursion_depth_vs_carry_exact_eleven_identity_20261212.md): excursion width and number of nonzero carries are distinct; we count the actual nonzero states, not just openings.
- [Alternating Fibonacci greedy defect and parity onset](https://github.com/eliottcassidy2000/math/blob/main/research/heraclitus-alternating-fibonacci-greedy-defect-and-parity-onset.md): a parity-forced exchange is a marked witness, not just a cost count. The two central digit types and one reflected seam play the same precise choice role.

No pi-specific approximation or universal first-excess assertion is made.
