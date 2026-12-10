# Erdős #25: information budget for adaptive phase coefficients

**Status:** PROVED adaptive extension of the
[weighted reservoir](erdos25_weighted_unit_reservoir_erdos_20261210.md),
with a sharp finite-cube obstruction to eliminating adaptivity cost.
Unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25)
is OPEN.

Use the same capped harmonic product, low valuation chart ℓ, and
one-sided unit majorants P_v of Haar excess ≤ε_X. Let every
coefficient have conductor ≤(log X)^B and suppose
`Σ_{χ≠1}|P̂_v(χ)|≤A` for all full valuation vectors. Write k for
the reservoir size, k→∞ and k=o(sqrt(log log X)).
On the good flag-count event let Z be the sampling record of
high flags, chosen reservoir R, and outside bits. The forced
high vector v⁺ is determined by ℓ,Z. Choose a random character C
from its coefficient distribution:
`
  Pr(C=χ | ℓ,Z) = |P̂_{v⁺}(χ)|/A   (χ≠1),
`
putting leftover mass at a dummy that produces no error. On a
bad flag-count event take the dummy. Assume A>0 (otherwise no
nonconstant modes). Let `I=I(C;Z | ℓ)` be conditional mutual
information (averaged over the independent-product low charts).
This quantity is to be evaluated for the chosen k.

Then the extra error from adaptive phase mixing is at most
`O(A e^{−c k} + A(I+1)/k)`.
In particular the harmonic upper bound has o(1) excess if for
some k as above, ε_X→0, log(2+A)=o(k) and A(I+1)=o(k).
High vectors may now choose which phase directions are read.

**Proof.** Write
`K_χ(Z)=|∏_{p∈R}(1+χ(p))/2|`
on the good flag-count event and zero otherwise, including the
dummy. For every nonprincipal χ, the one-character estimate used
in the weighted reservoir gives
`E[K_χ(Z)|ℓ] ≤ exp(−c₀k)+exp(−c₀L)`,
uniformly, when χ is fixed independently of the high record.
Let Q be the law with the same low charts and marginal high
records, and with C chosen from its conditional low-chart
marginal independently of Z. Let P be the actual adaptive law.
Then D(P||Q)=I. For threshold exp(−c₀k/2), Markov gives
`Q(K_C>threshold)≤exp(−c₁k)` for large X.
Data processing for relative entropy on that single event gives
`P(K_C>threshold) log(1/Q(K_C>threshold))≤I+log 2`.
Since K≤1, the claimed bound follows after multiplying by A.
The expected Fourier comparison is bounded by exactly this
coefficient-weighted attenuation. The mean excess and forcing
cost are unchanged, and we next use the same valuation-only
Harris/Kubilius upper bound and high-test restoration. ∎

## Sharp adaptive obstruction in an abstract phase cube

Take k independent uniform vectors in F₂^(k+1). After seeing
them, select a nonzero character annihilating their span.
The mark (1+χ)/2 has nonprincipal Fourier mass 1/2, yet its
selected reservoir attenuation is always 1. For any fixed
nonzero χ independent of the vectors, that same event has
probability 2^(−k), so making it certain costs at least
k log 2 nats of dependence by the same binary entropy bound.
The cost is at most (k+1) log 2 using the entire finite
character dictionary. Thus order-k information really can
cancel order-k mixing. This is a phase-cube obstruction to
a proof using only a per-vector Fourier norm, not a
counterexample to logarithmic density or an asserted
realization by a #25 residue system.

**Next test.** Bound I from the rule geometry rather than by
counting every possible character. A small determining record
for which witness or majorant is chosen is useful only to the
extent that it communicates little about the actual high-prime
reservoir. No such uniform certificate is known here.
