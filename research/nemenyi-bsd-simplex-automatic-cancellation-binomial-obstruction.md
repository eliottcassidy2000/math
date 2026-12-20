# Automatic cancellation cannot beat the BSD simplex at leading order

The [Chapter 15 staircase optimization](https://github.com/eliottcassidy2000/math/blob/6cfec88b19e90b4666a675db5cace43661aa22f4/research/euclid-bsd-weighted-frobenius-staircase-budget.md) and the [Newton-polygon optimality theorem](https://github.com/eliottcassidy2000/math/blob/281b09928e744b3b29c59f12d53f385a05f6e713/research/hadamard-bsd-simplex-optimal-among-monomial-certificates.md) concern certificates that test the monomials of an auxiliary-form power. Here is the obstruction if automatic coefficient cancellation is allowed, but the certificate must work for **every** element of the chosen monomial ideal. It does not rely on a cancellation-free expansion. It also gives a small instance where actual powering strictly beats the test at finite precision.

Use q prime and the monic page variable Φ, or the homogeneous page basis of the manuscript on a chart. Let an ideal contain the two monomials q^a Φ^j and q^b Φ^k, with j≠k. The target for the N-th power is (q^B, Φ^C), so every page below C must vanish mod q^B. For a mixing proportion 0≤θ≤1, suppose

```
N ((1−θ)a+θ b) + |a−b| + floor(log_q(N+1)) < B,
N ((1−θ)j+θ k) + |j−k| < C.
```

Then the ideal **cannot** be a uniform power certificate, even allowing all actual binomial cancellations.

## Binomial witness and sharp order of the margin

Choose the specific auxiliary form F=q^a Φ^j+q^b Φ^k. Its terms are in distinct monic pages. Take l to be a nearest integer to Nθ. On page (N−l)j+lk, the exact coefficient of F^N is
`binom(N,l) q^((N−l)a+lb)`.
There is no other term on that page, and its extra valuation from the binomial coefficient is at most floor(log_q(N+1)): by the factorial sum, each q-adic digit level contributes at most one carry. The displayed margins therefore put this page below C and its valuation below B. If a single generator already violates both bounds after multiplying by N, taking only that generator is an even simpler witness.

This is enough to recover the weighted supporting-line obstruction for uniform certificates with actual powering at leading order. For example, fix positive normalized targets x=B/N and y=C/N in the limit, and fix a monomial staircase with finite intercepts. If the lower convex hull meets the strict rectangle a<x, j<y, some point on a lower edge or vertex does so, and its margins grow linearly in N while the binomial gain is logarithmic. Thus a valid uniform certificate is still separated by a weighted line. The analogous finite-power statement for varying generator sets needs the displayed exponent-difference margins; it should not be applied without that control. This does **not** rule out specially chosen coefficients or a different non-monomial construction in the BSD argument.

The logarithmic term cannot simply be deleted. At q=2, N=2, the ideal (2,Φ) is a uniform certificate for squares into (4,Φ²): (2G+ΦH)^2=4G²+4GΦH+Φ²H². The mixed monomial at coordinates (1,1) would be rejected by a term-by-term test. More generally a carry can cost order log_q(N) digits, e.g. q=2, N=2^e and l=1. That is a genuine finite gain and still smaller than a fixed positive fraction of the block depth.

The link to [the named Zeckendorf carry register](https://github.com/eliottcassidy2000/math/blob/35f75aaf04890b51c85fe5006577b9fea3b184db/research/ramanujan_rule90_noncyclic_augmentation_only_shell_staircase.md) is the distinction between the geometric page of a term and the carry valuation of its coefficient. The Frobenius staircase controls the first; the worst-case binomial witness explicitly prices the second. Neither supplies the later global height transfer or point realization.
