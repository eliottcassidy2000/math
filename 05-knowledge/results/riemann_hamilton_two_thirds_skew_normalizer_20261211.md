# Tournament dictionary: the two-thirds power cancels Hamilton-count skew

**PROVED** (quantitative smooth-test comparison). For a uniformly
sampled tournament let H count directed Hamilton paths, M=n!/2^(n−1),
and σ²=2(n−2)/(n(n−1)). Put X=H/M. Among the [Box–Cox](https://doi.org/10.1111/j.2517-6161.1964.tb00553.x)
powers in 0<α≤1, the unique first-order skew cancellation is **α=2/3**.
Specifically let

    T_α = ((X^α−1)/α − (α−1)σ²/2)/σ.

For every fixed smooth compactly supported test f, and Z standard normal,

    E f(T_α) = E f(Z) +
        [(3α−2)/(3 sqrt(2n))] E f'''(Z) + O_(α,f)(1/n).

This includes the labelled, uniform A000568, and uniform
converse-merged sampling laws. At α=2/3 the error for such tests is
O(1/n). A monotone change of variable preserves exact atom sizes, and
a smooth-test improvement does **not** alone give a sharper Kolmogorov
bound. The power here is not the [Wilson–Hilferty cube root](https://pmc.ncbi.nlm.nih.gov/articles/PMC1076144/)
for a positive chi-square variable: the uncorrected score term is
negative chi-square-like and the next Walsh layer contributes a
second quadratic term.

More intrinsically, normalize a smooth transformation ψ at 1 by
ψ(1)=0, ψ'(1)=1. If it grows at most polynomially and is bounded on
a neighborhood of 0, then its first-order correction after subtracting
ψ''(1)σ²/2 is (1+3ψ''(1))/(3 sqrt(2n)) times E f'''(Z).
Thus the normalizing second jet is ψ''(1)=−1/3. Higher derivatives of
ψ do not enter this order.

## Proof

Write Y=X−1 and let Q denote its degree-two Walsh component divided
by σ. The [second-order score expansion](tournament_switch_walsh_path_forests_and_score_fluctuations_20261210.md)
gives

    Y = σ Q + (σ²/2)(Q²−1) + O_(L²)(n^(−3/2)).

The even-forest energy bound in the [one-arc note](riemann_tournament_hamilton_atom_stein_quotient_20261211.md)
and [Bonami hypercontractivity](https://www.numdam.org/item/?id=AIF_1970__20_2_335_0/)
give ||Y||_p=O_p(n^(−1/2)) and ||Y−σQ||_p=O_p(n^(-1)) for each
fixed p≥2. Expand ψ for |Y|≤1/2. Its cubic remainder has expected
magnitude O(n^(-3/2)), while outside that window any fixed polynomial
growth in |Y| is handled by using a sufficiently high fixed moment.
The difference Y²−σ²Q² has L1 norm O(n^(-3/2)) by Cauchy–Schwarz.
Consequently the normalized transformed variable is

    Q + ((1+ψ''(1))σ/2)(Q²−1) + O_(L¹)(1/n).

Taylor-expand the test f once, using bounded f'' and the bounded
fourth moment of Q. The weighted quadratic correction can be evaluated
against a normal: g(x)=(x²−1)f'(x) has bounded variation, and the
[quadratic-form bound in Shao–Zhang, Thm. 3.1](https://arxiv.org/pdf/1710.01554)
gives d_K(Q,Z)=O(n^(-1/2)) using the signed incidence matrix.
Its squared row norms are O(n^-2) and the squared contraction norm is
O(n^-1), as in the one-arc proof. Gaussian integration by parts
then gives E[(Z²−1)f'(Z)]=E f'''(Z).

For completeness, the smooth estimate on the *untransformed wedge*
needed here is quantitative:
    
    E f(Q) = E f(Z) − [sqrt(8)/(6 sqrt(n))] E f'''(Z) + O_f(1/n).

Use the Gaussian replacement of the
[sharp-rate argument](tournament_hamilton_walsh_stein_sharp_normal_rate_20261211.md).
The replacement of arc signs costs O_f(n^-2), by matching the first
three moments and the O(n^-4) fourth moments of each linear influence.
The Gaussian incidence spectrum gives the standardized negative sum of
n−1 centered squares, up to a multiplicative factor 1+O(1/n) and an
independent centered term of variance 2/n; both alter smooth
expectations by only O_f(1/n). For the negative-square sum, replace each
unit-variance centered summand by a Gaussian at scale (n−1)^(-1/2),
Taylor-expanding through the third order. Its skew is −sqrt(8).
The aggregate fourth-order remainder is O_f(1/n). At every replacement,
the partial sum without the exchanged entry has an f''' expectation
within O_f(n^-1/2) of the normal value, uniformly: a second Lindeberg
comparison applied to f''' matches through order two and has bounded
third derivative. The omitted summand's variance changes the reference
normal expectation by only O_f(1/n). This gives the stated O_f(1/n)
accuracy rather than merely an o(n^-1/2) expansion.

Since σ=sqrt(2/n)(1+O(1/n)), adding the test's quadratic contribution
to the wedge correction yields (1+3ψ''(1))/(3 sqrt(2n)).
With ψ(x)=(x^α−1)/α this is the announced (3α−2)/(3 sqrt(2n)).
For uniqueness, take a nonnegative nonzero test supported inside
(2,3); its Gaussian third-derivative expectation is positive.
Finally the exponentially small labelling bias from the one-arc note
transfers bounded test expectations to both unlabelled models.

**Dictionary entry:** a power reparametrization can remove the leading
signed defect without changing the preimage fibers. It is a correction
to the readout, not a change of tournament move, the counting measure,
or the observed set of Hamilton totals.
