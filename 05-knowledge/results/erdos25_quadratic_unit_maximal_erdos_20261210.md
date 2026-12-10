# Erdős #25: a pointwise maximal bound for quadratic unit phases

**Status: PROVED pointwise results for quotient phase models.**
The unrestricted fixed-residue problem
[Erdős #25](https://conjectures.io/problems/erdos25-erdos-25)
and the unrestricted single-sample common-unit rotation remain OPEN.

Let G=∏_p Z_p^× and J=G/G², with Haar probability. Write
u(n)=(n/p^{v_p(n)})_p∈G for the coordinatewise unit part and
u₂(n) for its projection to J. Both maps are multiplicative.
Let H_X=Σ_{n≤X}1/n. For every fixed f∈L^r(J), 1<r<∞,

    H_X^(-1) Σ_{n≤X} f(U u₂(n))/n  → ∫_J f     for Haar-a.e. U.

The whole sequence of cutoffs is controlled by an L^r maximal
inequality. A second result holds on the *full* G: for every
fixed f∈L^r(G), the paired harmonic ratio average

    H_X^(-2) Σ_{n,m≤X} f(U u(n)/u(m))/(nm)  → ∫_G f

for Haar-a.e. U. Neither assertion uses a rate of convergence
of the Haar masses of any selected prefix of rules.

## A reverse martingale for the independent prime sampler

For primes p≤X take independent geometric W_p with
P(W_p=e)=(1−1/p)p^(−e). The integer n=∏p^{W_p} has probability
∏_{p≤X}(1−1/p)/n when it is supported on those primes. Conditioning
on n≤X gives exactly the normalized harmonic law. This cap has
probability H_X∏_{p≤X}(1−1/p), bounded below by a positive
constant by Mertens. Consequently each harmonic single average
of a nonnegative test is bounded by a constant times the
unconditioned prime convolution average. The analogous ratio
average is bounded by the square of that constant times the
unconditioned ratio average.

Here is the direct [Rota-type](https://doi.org/10.1090/S0002-9904-1962-10737-X)
maximal calculation, valid on a compact abelian group. Take
independent group increments ξ_i, laws σ_i, and independent Haar U.
Write S_k=ξ₁⋯ξ_k and

    F_k=σ(U S_k, ξ_{k+1}, ξ_{k+2}, ...).

This is a decreasing filtration. If K_k is convolution by the law
of S_k and K_k* is convolution by the inverse law, then
Y_k=E[f(U)|F_k]=K_k* f(U S_k). Indeed because U is Haar,
U S_k is independent of the increments. Conditioning Y_k back on U
gives K_k K_k* f(U). Doob's maximal inequality and Jensen therefore
give

    || sup_k |K_k K_k* f| ||_r ≤ (r/(r−1)) ||f||_r.

The finite reverse filtrations give the same bound, so the infinite
supremum follows by monotone limits. On G, use ξ_p=u(p)^{W_p}.
The exact product-of-harmonic-caps comparison just proved gives
the desired maximal control for ratios.

On J, u₂(p) has order at most two. Its geometric increment is
the identity with probability p/(p+1) and u₂(p) with probability
1/(p+1). Unless the projection is trivial, the nontrivial eigenvalue
is (p−1)/(p+1)>0. This two-point kernel has a **symmetric Markov
square root**: give u₂(p) probability
(1−sqrt((p−1)/(p+1)))/2. Use the root increments as ξ_i.
Since convolution commutes and each root is symmetric,
K_k K_k* is precisely the unconditioned original prime kernel.
Harmonic-cap domination yields the single-sample maximal bound on J.

## Identification of the limit and finite valuation marks

For any locally constant phase test, only finitely many prime
coordinates and unit digits are relevant. Restrict each of those
valuations first to a fixed finite range. Each combination of
valuation and required unit digits is then a periodic condition on
n, with the CRT proportions of independent local Haar variables.
Let the finite valuation range grow; the excluded harmonic
proportion is bounded by a sum of p^(−e) tails. Thus any such
phase test averages to Haar, uniformly over the starting rotation.
For ratios it suffices to test on finite characters, for which
the average is the product of the two single-sample Fourier
averages with opposite frequencies. Density of locally constant
tests in L^r and the maximal bounds extend these limits pointwise
to each fixed L^r test (approximate in L^r, use the maximal bound
on the error, and let its norm tend to zero).

For the single-sample result one may also keep arbitrary valuation
marks on a **fixed finite prime set P**. For a fixed valuation chart
v, insert its indicator into the harmonic average. The absolute
maximal bound is unchanged by domination with the unmarked positive
average. The finite-character computation now gives the chart's
geometric mass times the Haar mean of the test. Hence, for every
fixed bounded Borel F on Z_{≥0}^P × J, for Haar-a.e. U,

    H_X^(-1) Σ_{n≤X} F((v_p(n))_{p∈P}, U u₂(n))/n
      → E F(V_P,U_Haar),

where the geometric valuation vector V_P is independent of Haar.
Indeed apply the chart result to its countably many slice tests
and truncate high valuation charts, whose total harmonic mass is
uniformly bounded by the same tail estimate.

As a consequence any fixed countable family of such Boolean marked
rules, activated at their specified finite thresholds, has this
logarithmic density for almost every common quadratic rotation.
The full undelayed Boolean union gives the upper bound and finite
unions give the lower bound, since activation changes only finitely
many initial integers for a given finite union. This is a quotient
model, not an assertion that an unrestricted singleton system
depends only on these valuation and quadratic marks.

## Where the transfer stops

At an order-three cyclic phase, a single geometric increment has
three distinct masses proportional to (1,p^(−1),p^(−2)). It is not
symmetric even after a translation and cannot be the convolution
square of a symmetric probability. The direct martingale proof
therefore controls its paired ratio but not its single arithmetic
phase. Separately, the finite-valuation argument does not handle
witnesses that adaptively inspect an unbounded set of valuations.
Either obstruction matters for the remaining
[common-unit reduction](erdos25_quenched_high_unit_reduction_erdos_20261210.md).
