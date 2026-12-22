# Boundary random-erasure crossover for Pascal and stable clustered Smith banks

Develops the [full-grid balanced-basis duality](https://github.com/eliottcassidy2000/math/blob/892f7c3954e737d82802a0b3cf5fcd6d4d533579/research/euclid-pascal-full-grid-balanced-bases-minimum-erasure-supports.md) and complements [Shannon's leading-digit random-erasure Gumbel law](https://github.com/eliottcassidy2000/absolute-shtuka/blob/ea75ec617976a5a1547f88e41c030c5ecb9932be/research/shannon-project03-stable-cluster-smith-random-erasure-transition.md). In a different scaling near complement-depth boundaries there is a Poisson law multiplied by a finite independence polynomial, not simply a Gumbel.

## Exact dual recursion

On N=p^L full Pascal addresses, a balanced d-set has balanced complement of size m=N−d. Therefore an erasure set preserves the d-row rank iff it is independent in the m-row prefix bank (contained in a basis). This also preserves the *entire* Smith spectrum on the corresponding complete stable deep cluster under Shannon's all-depth hypotheses; it is an equality of erasure masks, not of the actual exponents.

Write m=aP+b, P=p^k, 1≤a≤p−1, 0≤b<P, N=pPt. Let each physical address be independently erased with probability ε. For each next-digit class of t identical columns of the complement bank, at most one erasure is possible in an independent set. Define

    A0=(1−ε)^t, A1=tε(1−ε)^(t−1), A=A0+A1, ρ=A1/A.
    f0=Pr(Bin(p,ρ)≤a), f1=Pr(Bin(p,ρ)=a+1), f=f0+f1.

First enforce no repeated digit class, which has probability A^(pP). Conditioned on it, erasure occupancy of the p digits within each low residue is iid Bernoulli(ρ). Independence also requires at most a+1 occupied digits in each low residue, with residues having exactly a+1 forming an independent set of the lower b-row bank. This follows directly from the rank recursion: their extra contributions must be independent and all local columns must be distinct. Let J(P,b;q) be the probability that the independent-Bernoulli(q) set of P residues is independent in the b-row prefix. Then the exact rank-survival probability is

    A^(pP) · f^P · J(P,b;f1/f).

This is a scalar recursion, not a factorization approximation. Its boundary values are J(P,0;q)=(1−q)^P and J(P,P;q)=1.

## Poisson-polymer crossover (fixed copies t)

Let P→∞, p,a,t fixed, and b fixed or tending to infinity arbitrarily slowly with P.

1. **No extra physical copies, t=1.** At ε=c P^(-1/(a+1)), c>0, A=1 and f^P→1. The activated low residues have probability λ/P+o(1/P), where λ=binom(p,a+1)c^(a+1).
2. **Physical copies, t>1, a=1.** At ε=c/√P, A^(pP)→exp(−p binom(t,2)c²), f^P→1, activation λ=binom(p,2)t²c².
3. **Physical copies, t>1, a≥2.** At ε=c/√P the same duplicate penalty survives but the activation rate tends to zero: λ=0.

For fixed b let Q be the least p-power≥max(1,b), and I_{Q,b}(z) the ordinary independence polynomial of the b-row Pascal matroid on Q addresses (I_{Q,0}=1). Active residues project onto the Q visible residue classes; each has limiting independent Poisson count λ/Q. To remain independent, each class needs count 0 or 1 and the selected classes must themselves be independent. Thus

    lim J = exp(−λ) I_{Q,b}(λ/Q).

The overall survival law multiplies this factor by the duplicate penalty in cases 2 and 3. If b→∞, J→1 instead: a bounded random number of activated residues are distinct mod the greatest p-power≤b with probability tending to one, and those first complete rows already make them independent. This holds without assuming b/P has a positive limit.

The complement boundary b is therefore a genuinely relevant control. For binary t=1,a=1 and fixed b=0, the limit is e^(−c²), the usual pair-obstruction law. At b=1 it is e^(−c²)(1+c²); at b=2 it is e^(−c²)(1+c²/2)^2; at b=3 it is e^(−c²)[(1+c²/4)^4−(c²/4)^4]. When b tends to infinity at this scale, survival tends to 1. Such a finite shift across a dyadic rank boundary changes the limiting law even when the relative depth tends to the same ratio.

All polynomial factors count physical marked survivors after the rare-event limit, not arbitrary independent lower digits. For example at binary N=4P, m=P+3, c=0.8 the exact recursion tends to 0.151877569978242; at P=16,256,4096 values are 0.20568807,0.16719354,0.15584306. At N=2P, m=P+1,c=1 the limit is 2/e, with exact values 0.73588654,0.73575935,0.73575888 at the same P. At p3,t1,a2,b3,c=.75 the limit 0.973219212558 is verified against the increasing-grid exact formula. These numerical evaluations illustrate the proof, not independently assert it.

## Archive mechanisms

- [S135 priority-aware word acceleration and prime-renaming loss](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S135.md) separates rare actual activated fibers from arbitrary shortcut counts.
- [S258 native Zeckendorf carry guards](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S258.md) distinguishes genuine residual digit state from scalar slope; b is exactly that residual mark.
- [S239 normalized precision-cycle cutoff](https://github.com/eliottcassidy2000/math/blob/5bf3f7722a07f99b492de31115f275bcec95ccb0/00-navigation/S239.md) suggests carrying a small exact polynomial factor rather than an aggregate limit alone.

The integral interpretation requires deep-cluster stability for every minor order, as in Shannon's cited theorem. This is not a claim that a nonlinear prime array obeys independent erasure statistics or that global shtuka descent is established.
