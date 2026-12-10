# Erdős #25: quenched unit rotations reduce to polylogarithmic prime axes

**Status:** PROVED almost-sure concentration around a partial phase
average, and a conditional density theorem without a prefix-rate
assumption. It does not prove almost-sure density for arbitrary common
rotations or the fixed-rotation [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

Let a_i modulo m_i be one residue per distinct modulus. Sample
one Haar profinite unit U=(U_p)_p and rotate all labels by U.
Let F_X(U) be the normalized harmonic hit count for n≤X
(ordinary proportions also work), with each rule activated at its
modulus. Write
`F̄_X(U_{≤z})=E[F_X(U) | U_p for p≤z]`.
For z=(log X)^4 and almost every U,
`
   F_X(U) − F̄_X(U_{≤z}) = O(1/sqrt(log X))
`
simultaneously through all large integer cutoffs X. All constants
in the probability bound are independent of the residue rules.

## Proof

In one rotated residue class modulo m, the jth positive hit
after activation is at least jm. Its entire harmonic mass up
to X is at most H_floor(X/m)/m, hence its normalized mass is
≤1/m. Its ordinary proportion is also ≤1/m. Varying U_p
affects only rules with p|m_i. The change of union mass is
bounded by the sum of these per-rule bounds (or twice that
sum by the symmetric difference bound). Because the moduli
are distinct, the oscillation is at most
`2 Σ_{m≤X,p|m} 1/m = 2 H_floor(X/p)/p`.
Condition on all low unit coordinates. The remaining U_p are
independent, and only finitely many influence the count.
[McDiarmid's inequality](https://doi.org/10.1017/CBO9781107359949.008)
therefore gives, for an absolute c>0,
`
 Pr(|F_X−F̄_X|>t | U_{≤z})
    ≤ 2 exp(−c t² z/(log X)²),
`
using even the sum over all integers p>z to bound
`Σ_{p>z}p^{-2}≪1/z`. At t=K/sqrt(log X) for large fixed K,
this is summable over integer X. Borel–Cantelli proves the claim. ∎

## What the conditional mean still requires

For fixed low coordinates, F̄_X has an exact representation.
At each integer n the high normalized unit vector of
U^{-1}n is Haar independently of those low coordinates,
regardless of n. Integrate over a formal high unit vector w.
For each fixed w this simply **selects a subfamily** of
the rules by their high unit marks. That subfamily has the
same gcd tests as before, arbitrary low unit marks, and no
unit tests at p>z. Its Haar mass averaged over w equals the
original Haar mass W_X: the low marked phases are uniform
under profinite Haar for every fixed low rotation.

Thus if a deterministic harmonic upper estimate with o(1)
excess is available uniformly for these low-marked subfamilies,
then almost every common rotation has logarithmic density W
with **no required rate of Haar approximation by prefixes**.
The fixed prefixes give the usual uniform lower limit.
One sufficient example is when the low marks fit a common
conductor D_X with log D_X=o(sqrt(log log X)), uniformly over
the high-phase selection; the
[marked orbit theorem](erdos25_marked_valuation_orbits_erdos_20261210.md)
then gives the required upper estimate. The arbitrary unit
phases at p>(log X)^4 cost only the concentration error.
The same reasoning can use a uniform low-phase Fourier
majorant certificate instead of a common conductor.

For arbitrary original labels the low unit marks at primes
p≤(log X)^4 can still have huge joint conductor and large
individual prime powers, so the known deterministic theorem
does not close that step. In particular this does not turn
the unconditional [L¹ theorem](erdos25_general_valuation_orbit_harmonic_erdos_20261210.md)
into an unconditional almost-sure theorem.

**Why activation matters here.** The coordinate oscillation
uses the jth hit being at least jm, uniformly in the chosen
label. Without activation an early residue can carry a fixed
harmonic weight and this bound by 1/m is false.

## Addendum: cut off prime-power depths, not only prime axes

The same concentration theorem holds if the conditioning record
includes only the residues of U_p modulo p^{d_p}, where
d_p=max{j:p^j≤z}, with d_p=0 when p>z. Write each Haar unit
as its first nonzero digit (uniform among 1,...,p−1) and
independent uniform subsequent base-p digits. Changing the
digit of depth j affects no label whose reduced conductor
does not contain p^j. Its oscillation is therefore
`≤2 H_floor(X/p^j)/p^j`: divisibility by p^j of the reduced
conductor implies divisibility of the original modulus.
All unrevealed digits have p^j>z, and distinct prime powers
are distinct integers. The same bound on the sum of squared
oscillations follows by comparison to Σ_{q>z}q^{-2}.
The first digit is included in this argument, even at p=2
where it is deterministic.

For the conditional mean use the corresponding kernel
K_p=ker[Z_p^×→(Z/p^{d_p})^×]; d_p=0 means the full group.
After a representative of the known class has been factored
out, the unseen unit is Haar in K_p. Fix one representative
per class mod p^{d_p}. On any passing low mark, both the
normalized arithmetic unit and the label have the same
class after removing the known rotation, so dividing by
its representative puts them in K_p. Integrating the
unseen rotation is therefore equivalent to selecting rules
using a formal Haar kernel vector, independently of n.
The retained deterministic phase tests have individual
prime-power depths ≤z (joint conductor can still be enormous).
Thus the quenched problem localizes to low depths even at
the small primes, not just to low prime support.
