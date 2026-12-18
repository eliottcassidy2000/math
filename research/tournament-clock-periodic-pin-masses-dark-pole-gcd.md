# The dark-pole gcd law survives period two, and survives any period on its grid

Euler's [uniform-mass gcd law](./tournament-clock-uniform-pin-dark-poles-gcd.md) has two distinct extensions. With **alternating positive masses**, it holds for *arbitrary* free marks. With **any period p**, it holds when the endpoints and free marks lie on the period grid. Without that grid, period three can both erase a pole predicted by the gcd and create a dark pole when the gcd is one.

Write N for the Dirichlet length (bonds 1 through N−1), A=tridiag(−τ,d,−τ) with d≥2τ>0, and g=gcd(N, all free positions). By the [universal dark-pole classification](https://github.com/eliottcassidy2000/math/blob/8eb8de9606eb33e3172320234d6baddcfa6c717c/research/tournament-clock-universal-dark-poles-common-block-spectrum.md), darkness is equivalent to a Dirichlet solution of A x=λR x with x_j=0 at every free mark. Positive masses can be restored on free sites without affecting such solutions. A generalized eigenvalue λ here corresponds to the reciprocal budget-pole parameter.

## Alternating masses: exact mode pairing, no restrictions on marks

Restore mass a>0 at every odd site and mass b>0 at every even site. The free positions are arbitrary. Pair the usual sine modes of indices k and N−k; their values satisfy φ_(N−k)(j)=(-1)^(j+1)φ_k(j) for φ_k(j)=sin(kπj/N). Their span is equally the span of the odd-site and even-site restrictions of φ_k. For 1≤k<N/2 both restrictions are nonzero and the pencil on that span is precisely
```
 [ d−λa          −2τ cos(kπ/N) ]
 [ −2τ cos(kπ/N) d−λb          ].
```
Thus there are two roots of (d−λa)(d−λb)=4τ²cos²(kπ/N), and neither eigenvector coefficient vanishes. The physical zero set of both modes is exactly where N divides k j, regardless of the contrast a/b. If N is even, the unpaired index k=N/2 lives entirely on odd sites and has eigenvalue d/a; its zeros are exactly the even sites.

The regular modes are dark precisely when N/g divides k, and each such index below N/2 contributes two. If g is odd this gives g−1 modes; if g is even it gives g−2 and the unpaired odd-site mode adds one. Therefore the hidden count is always **g−1**, with the displayed two-band pole values. The uniform mass case is not needed for the nodal pattern.

## Period p on its marked grid

Restore a fixed positive p-periodic vector of masses when p divides N and every free mark is a multiple of p. The successive pinned intervals, with Dirichlet lengths p n_i, all start in the same phase of the period. Write the one-period unimodular transfer as M(λ), advancing (x_1,x_0) to (x_(p+1),x_p). On an interval of n periods starting at x₀=0, the right Dirichlet value is x_(pn)=(M^n)₂₁ x₁. Cayley–Hamilton gives
```
 (M^n)₂₁ = M₂₁ U_(n−1)(tr M/2).
```
Thus the block spectrum comprises the base zeros M₂₁=0 and the roots with tr M/2=cos(kπ/n), 1≤k<n. Taking the intersection over n_i amounts exactly to replacing them by gcd(n_i): the rational angles k/n in (0,1) agree precisely at denominators dividing that gcd. The universal dark values are therefore **exactly the Dirichlet spectrum of the first g sites in length units**, where length g means g−1 interior pins and g=p gcd(n_i). Positive Jacobi masses make those g−1 values real, positive and simple. This is an equality of spectra, not merely of counts.

For example N=27 with a genuine three-periodic mass profile and marks at 9 and 18 still hides eight modes. Adding a mark at 3 still leaves two. Off-grid marks cannot be handled by the same transfer prefix without accounting for the shifted phase.

## Sharp failure of the unsynchronized shortcut at period three

Use d=2,τ=1. At N=6 and free marks 2,4, the three pinned blocks each have one site. Take three distinct phase masses; the pinned sites 1,3,5 have distinct Dirichlet eigenvalues, so there is no shared pole despite g=2.

Conversely use the three-periodic pattern (1,1,1/2), N=7, and the single free mark 2. Here g=1. Nevertheless the vector on sites 1 through 6
```
 (1, 0, −1, −1, 1, 1)
```
with zero exterior values solves A x=2 R x and vanishes at the mark. Its neighboring values at the free mark sum to zero. Thus it gives a genuine universal dark pole λ=2. This is why a positional gcd alone cannot replace the phase register beyond the alternating exception.

## Archive probes and a small replay

- The [degree-27 Pollock clock](https://github.com/eliottcassidy2000/math/commit/fa7888b6e0810a1c2908acaa1532add3840bad04) keeps the local factor-degree register distinct from global irreducibility. At Dirichlet length 27 here, marks 9 and 18 likewise preserve only the length-9 spectrum; adding mark 3 retains only the length-3 spectrum. The numbers agree with a three-level length tower, not a polynomial factorization of the Pollock object.
- The [alternating phase threshold](https://github.com/eliottcassidy2000/math/commit/d48618314b705cb42d8dab3e9e4a918a6b8503e4) distinguishes the two signed starting phases of the same pattern, and at large fold depth one wins. Here alternating pin masses are different again: exchanging their phases pairs the bands and can change the unpaired eigenvalue d/a, but the zero sets stay the same. For even N the staggered mode is a direct test separating pole **number** from pole **value**.
- The [odd-slip finite differences](https://github.com/eliottcassidy2000/math/commit/9e4225c0d85c861cdd3d872a9089e0e34b0dbb27) use a four-or-more-site signed exchange that preserves a lower register. The companion [local four-pin note](./tournament-clock-local-four-pin-jet-separator-at-any-bias.md) realizes that move on a Green bridge: its polynomial has roots 1 and exp(±2θ), so the uniform-bias limit gives the literal third finite difference, and the higher signed read separates it.

A floating-point check constructed all 450 paired modes for 3≤N≤31 with d=3,τ=1,a=5/4,b=5/2. The largest absolute recurrence residual was below 1.2×10⁻¹⁴. The phase and mode-count conclusions above follow from the exact paired transform, not this check.
