# Oblique central detectors have a linear dimension law at large primes

**PROVED** for all coefficient modules in the stated prime range.
Contrast the single-orbit permutation detector, whose cost can
be exponential in the number of active central axes.
This extends the
[one-center detector calculation](heisenberg_central_detector_minimum_module_20261210.md);
it takes place on the finite arithmetic source, not on Habiro.

Let P be a finite class-two group of exponent p for odd p, with
center Z and V=P/Z. Fix a nonzero F_p-linear functional λ on Z.
The alternating form ω_λ on V is λ applied to commutators.
Suppose its rank is 2s, with s>=1. We ask for an elementary abelian
coefficient module M, an extension E of P by M, and one linear reading
μ:M→F_p such that for **every** z in Z and every lift z̃ in E,
```text
μ(z̃^p) = λ(z).
```
All those powers are in M. If p>2s+2, the minimum dimension
of M for this simultaneous test is exactly **2s+1**. The upper
bound works at every odd prime. For a product of Heisenberg
factors, s is the number of central coordinates on which λ
is nonzero. The quantifier “every lift” specifies a well-defined
marked scalar reading; both constructions and the small-dimensional
lower bound allow that reading to be independent of the lift.

## 1. Lower bound via the p-power linear map

Suppose dim M=d<=2s. A finite p-group acts on its F_p-module
with an invariant flag of length d and trivial one-dimensional
factors. One proof takes a nonzero fixed vector (count orbits
on the nonzero vectors, whose number is not divisible by p)
and then inducts on the quotient. Therefore each iterated
commutator with E moves one step down the flag. Since
γ_3(E)⊆M, this gives class(E)≤d+2<p.

Apply the [Lazard correspondence](https://www.numdam.org/item/?id=ASENS_1954_3_71_2_101_0)
in its finite class-less-than-p range. It identifies group p-th
powers with multiplication by p in the Lie ring, carries M to
its original additive F_p-space, and carries the class-two
quotient P to its associated Lie algebra. The formula
```text
b(ξ) = p ξ̃
```
is independent of the lift in the Lie ring because pM=0, and
defines an F_p-linear map from the quotient Lie algebra to M.
Bilinearity gives b([ξ,η])=[b(ξ),η̃]. In particular if
b(ξ)=0, then λ([ξ,η])=0 for all η; also b(z) commutes with
every η̃ for central z.

Choose a 2s-dimensional complement to the radical of ω_λ
in V and lift it linearly to the quotient Lie algebra, obtaining
a subspace U. The last implication makes b injective on U.
Take z with λ(z)≠0. If b(z)=b(u) for some u∈U, then
b(u) commutes with every η̃, which implies
ω_λ(u,η)=0 for every η. Nondegeneracy on U gives u=0.
But b(z) cannot be zero because μ(b(z))=λ(z)≠0.
Thus b(U) and the line b(z) together give dimension at least
2s+1, a contradiction. This proves the lower bound without
assuming the coefficient module is permutation, semisimple,
or trivial on the center.

## 2. Optimal construction by a smaller symplectic quotient

Use a linear splitting of Z in the quotient Lie algebra.
Projection V→V/rad(ω_λ) in that splitting, together with
λ on Z, is a surjective Lie homomorphism to a symplectic
Heisenberg Lie algebra of dimension 2s+1 over F_p.
The only bracket is ω_λ on its symplectic part.

Lift the symplectic basis and its standard alternating form
to Z/p². The resulting free class-two Lie ring has additive
rank 2s+1 over Z/p²; its group law is X*Y=X+Y+[X,Y]/2.
Reduction modulo p has elementary abelian kernel of F_p-dimension
2s+1. Pull this extension back along the finite Heisenberg
quotient map from P (also obtained with the class-two group law).
A central z maps into the central line, so every lift of z has
p-th power equal to λ(z) times its p-scaled central generator:
any added kernel coordinate has p times zero. Reading that
coordinate gives μ. Thus the upper bound meets the lower one.

The construction makes the central action on M trivial, so
the reading can be applied at the marked cyclic inertia subgroups
in the arithmetic twins. An absent analytic survival statement
is not gained from the finite group calculation. For small
primes outside p>2s+2 the class truncation in the lower bound
can fail; the two-dimensional detector at p=3,s=1 shows
that the universal extrapolation would be false.
