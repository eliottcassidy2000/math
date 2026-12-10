# Erdős #25: infinitely many transient valuation marks at all cutoffs

**Status: PROVED marked common-rotation models.** This removes finite
valuation support for an arbitrary catalogue of transient marks. It
does not resolve unrestricted [Erdős #25](https://conjectures.io/problems/erdos25-erdos-25).

Use the [pointwise phase theorem](erdos25_quadratic_unit_maximal_erdos_20261210.md)
on the quadratic quotient J of the profinite units. Put
W=(W_p)_p with independent geometric laws P(W_p≥e)=p^(−e),
and let μ denote its law. Take valuation events B_j, each
depending on only finitely many primes P_j, and heights L_j
at least as large as every prime in P_j. Assume only

    μ(limsup_j B_j)=0.

The event probabilities may have divergent sum. On integers record

    I_j(n) = 1[n≥L_j] · 1_Bj((v_p(n))_p).

For every fixed bounded Borel test F of the whole binary catalogue,
any additional fixed finite-prime valuation data, and the quadratic
unit phase, its harmonic averages along the integers with a common
Haar unit rotation converge almost surely through all cutoffs. The
limit is the expectation of F with bits 1_Bj(W), the corresponding
finite marks of W, and an independent Haar phase. The test need not
be continuous in the recorded bits or decidable by a finite valuation
tree.

## Uniform truncation from the harmonic cap

Write Z_X=∏_{p≤X}p^{W_p}. Its law conditional on Z_X≤X is
the normalized harmonic law on n≤X: the atom at n before
conditioning is ∏_{p≤X}(1−1/p)/n. The conditioning event has
probability bounded below absolutely by Mertens.

Suppose Z_X≤X and some bit with j>k is recorded at n=Z_X.
By activation all primes of P_j are ≤Z_X≤X. Their valuations
in Z_X are exactly W_p, so W∈B_j. In particular, regardless
of how many marks may fire at an integer,

    (1/H_X) Σ_{n≤X} (1/n) · 1[there exists j>k with I_j(n)=1]
      ≤ C μ(∪_{j>k} B_j),

uniformly in X. There is no union bound over the individual
B_j on the right. The upper bound tends to zero by continuity
from above and the limsup assumption.

On replacing all bits past k by zero, the pointwise phase
theorem applies: for n≥max_{j≤k}L_j the surviving bits depend
on a fixed finite set of valuations. The discarded initial
integer range is negligible. The error in the harmonic averages
is bounded by the display times 2||F||∞, uniformly in the
rotation, while the error in the independent reference
expectation is at most 2||F||∞ μ(∪_{j>k}B_j). Intersect the
full-measure rotation sets over k and let k tend to infinity.

## Scope and hostile tests

* One can keep the entire squarefull core of n, with all exact
  exponents at primes appearing to at least the second power,
  as well as arbitrary quadratic phase information. Use the
  marks {v_p≥a}, a≥2, and activate them at p^a. The total
  geometric mass of these marks over all p,a is finite.
* Even a single Boolean test that no prime square divides can
  have positive reference mass but no finite negative certificate
  for the existence of a square. Transience here is not
  the same as the almost-sure two-sided finite decision rule.
* A nonsummable catalogue is possible even with heights tending
  to infinity: repeat {v_p≥2} p times for each prime p and use
  heights at least p. The summed masses include Σ_p1/p,
  but only finitely many distinct square-flag blocks fire
  almost surely, and every block has finite length.
* Without transience, take B_j to be the whole valuation space
  and L_j=j. Each integer has finitely many recorded ones, while
  the reference sequence has infinitely many. The bounded
  Borel test for infinitely many ones is then an exact failure.

The same argument works for the full-unit **two-sample ratio**
model. Allow a finite-support event B_j of two geometric valuation
vectors, with a threshold on each sample at least as large as
its own supporting primes. The product of the two harmonic caps
gives the same uniform union-tail bound with a squared absolute
constant. The pointwise ratio theorem allows any fixed finite
marks of both samples: test finite phase characters and
multiply the two CRT harmonic limits; positive domination by
the unmarked ratio maximal operator extends to the needed
Borel slices. This does not turn the full-unit *single*-sample
kernel into a symmetric one.

The remaining single-sample valuation difficulty includes
unrestricted first-power marks across all primes: even a fixed
reference path then has infinitely many active bits almost surely.
A successful extension needs additional structure of the test,
rather than merely a geometric bound on one-time marginals.
