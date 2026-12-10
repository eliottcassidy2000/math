# Erdős #25: a joint Dini criterion for common unit rotations

**Status: PROVED a sufficient regularity condition for almost-sure
logarithmic density under common unit rotations.**
It allows the full unit group and all valuation coordinates, without
a quadratic restriction or finite valuation support. The condition is
not known for every singleton union; the deterministic problem and
the unrestricted common-rotation problem remain OPEN.

## The condition

Let G=∏_p Z_p^× with Haar probability and let ν be the independent
geometric law P(W_p≥e)=p^(−e). Write u(n)=(n/p^{v_p(n)})_p.
For y≥2 let P_y be the orthogonal projection on L²(ν×Haar) that
keeps only valuations at primes ≤y and only unit Fourier characters
of conductor ≤exp(y). The unit projection need not be positive.
For a bounded Borel test F, assume the squared errors are summable:

    Σ_{j≥1} ||F−P_(2^j)F||²_(L²(ν×Haar)) < ∞.                 (D)

For W drawn from ν, put Z_X=∏_{p≤X}p^{W_p}. Let

    M_X F(U)=E[F(W,U u(Z_X)) | Z_X≤X].

Then for Haar-almost every U, M_X F(U) tends to ∫F through every
integer cutoff. In particular this applies to a countable family of
activated singleton rules whenever its full undelayed Haar indicator
F satisfies (D). These singleton rules can use arbitrary residues
and unrestricted valuation and unit coordinates.

## Uniform cancellation on the retained chart

The cap has probability H_X∏_{p≤X}(1−1/p) bounded below, and
conditional on the cap Z_X=n has probability 1/(nH_X).
Haar invariance and Jensen give

    ||M_X F||_(L²(U)) ≤ C ||F||_(L²(ν×Haar)),

uniformly in X. More precisely, once n has been sampled, the
valuation coordinates through X equal v_p(n) and those above X
remain independent with their original geometric laws.

Take a single mode g(W)χ(U) in the range of P_y, with χ nonprincipal
of conductor q. Let D=q times the product of primes ≤y not dividing q,
so log D=O(y) by Chebyshev. Write n=dm, with d supported on the
primes dividing D and (m,D)=1. The retained valuations depend
only on d. On the free factor m, χ(u(m)) is just the Dirichlet
character χ(m), restricted to units modulo D and zero elsewhere.
The latter has period D and mean zero: the projection from
units modulo D onto units modulo q is surjective. Uniformly
in Y, its partial harmonic sum through Y is O(log(2D)), by
splitting at D and using partial summation after the first period.
Consequently the absolute output coefficient at χ is bounded by

    O(log(2D)/H_X) · Σ_{d supported on primes of D} |g(v(d))|/d
      ≪ y log(2y) ||g||_2 / log X.

Here y≤X, so the retained valuation coordinates are fixed under
the cap conditional on n. The reciprocal sum equals
∏_{p|D}(1−1/p)^(-1) times the independent geometric mean of |g|.
The product is O(log log(3D)): split its primes at log(3D), use the
Mertens product below and the elementary bound on the number of
larger prime factors above. These uses of Mertens can be found in
[Rosser–Schoenfeld](https://projecteuclid.org/journals/illinois-journal-of-mathematics/volume-6/issue-1/Approximate-formulas-for-some-functions-of-prime-numbers/10.1215/ijm/1255631807.pdf).

Sum the squared mode estimates by Parseval. This is where a
large number of small-conductor modes costs no factor in the
estimate. The principal component F₀(W)=∫F(W,U)dU is scalar.
Its cap mean tends to the independent geometric mean, first
for finite-coordinate valuation tests by elementary CRT
frequencies and valuation truncation, then for general F₀
by the uniform cap bound and approximation.

## From a log grid to all integers

Apply the estimates to the nonprincipal part of F. Fix c>1,
take X_k=floor(exp(c^k)), and choose y_k to be the dyadic power
just below sqrt(log X_k). Each j occurs as log₂ y_k at most O_c(1)
times. Thus the sum of squared L² norms of the approximation
errors after M_(X_k) is finite by (D). The retained nonprincipal
norms are square summable by the cancellation estimate. Chebyshev
and Borel–Cantelli give convergence on that grid.

There is also a comparison between adjacent cutoffs for arbitrary
bounded F, even though M_X F itself need not be monotone. For
X≤X', couple the harmonic samples when n≤X by keeping the same n.
The added integers have mass at most 1−H_X/H_X'. For n≤X, the
new auxiliary valuations differ only by setting the primes in
(X,X'] to zero; their probability of any change under the
coupling is at most Σ_{X<p≤X'}1/p. The unit phase stays fixed.
Consequently the difference is at most

    2 ||F||_infty · (1−H_X/H_X' + Σ_{X<p≤X'}1/p).

When log X'/log X≤c this is O(||F||_infty log c)+o(1) by
Mertens. Intersect the full-measure grid sets for countably
many c decreasing to one. This proves convergence at all
cutoffs without a maximal inequality for nonsymmetric phase kernels.

## Application and how to check the hypothesis

Represent a singleton class modulo m by its indicator as a function
of the valuations W and the full unit phase; the independent product
law is exactly the Haar CRT law of the corresponding profinite
integer. Use the full undelayed union as F. Under the cap a rule
with m≤n≤X sees no auxiliary valuations above X, so the activated
union average is bounded above by M_X F(U). For the lower bound
each fixed finite prefix has its periodic Haar density for *every*
rotation, and the prefix densities increase to ∫F. This gives
almost-sure logarithmic density equal to the Haar union mass.

An immediately usable sufficient condition for (D) is approximation
by Boolean charts using those valuation primes and one unit conductor
≤exp(2^j), with Haar symmetric differences summable in j. The charts
need not be actual rule prefixes; orthogonal projection can do better
than any one such chart. For an unmarked phase test f(W,U)=f(U),
(D) is just finiteness of
Σ_χ |fhat(χ)|²·(1+log log(3 conductor(χ))), up to absolute
constants and the ordinary L² requirement.

The proof does not show that arbitrary singleton Haar unions have
this summable joint regularity, nor that averaging over rotations
can be replaced by the fixed rotation U=1.
