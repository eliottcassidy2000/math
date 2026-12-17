# One 37-clock sheet slip needs 5 checksum bits, 6 under Frobenius square, and 10 under Frobenius

A single wrong vertex sheet can spoil location in either [perfect bag calibration](https://github.com/eliottcassidy2000/math/blob/f8b687fee1c2a6eb9227db07d3303b773c71391e/research/heraclitus-period37-quadrilateral-sheet-gauge-location.md). Rather than adding membership queries to each quadrilateral, suppose we can take **trusted XOR checks of the calibration itself** against its intended frame. These checks are not affected by the sheet slip they report. Count binary output coordinates, not the support size of an XOR. The exact minimum to identify no slip or any one of the 18 possible slipped vertices is:

| Required covariance of the syndrome | Minimum bits |
|---|---:|
| None | 5 |
| Frobenius squared | 6 |
| Frobenius | 10 |

The intended gauge is transported along with the physical gauge. Thus the drift d is a difference in F₂^18 / ⟨all-ones⟩, not an absolute gauge fixed under the affine Frobenius action. Frobenius permutes the drift coordinates by one 18-cycle (the transition sheet bits cancel in the difference). The checksum is a linear map L on this quotient; equivariance means LFd=T Ld for an invertible binary recoding T. After reading the syndrome, look it up and correct the designated sheet. In contrast to a location-only read, the output identifies the slipped **vertex** itself, even before any quadrilateral is given.

## Five bits without transport and six for the square

Write v_i=L([e_i]). Identifying one slip or none is precisely that the v_i are 18 distinct nonzero vectors. Respecting global reversal is precisely Σ v_i=0. Without a transport constraint, five bits are necessary by the 19 cases and sufficient: in the binary integer representation use the labels 2 through 15 followed by 16, 18, 20, 23. The first group XORs to 1 and the four extra labels XOR to 1.

Under F² the vertices form two 9-cycles. An equivariant output therefore contains an orbit of length 9. Over F₂ a primitive ninth root has degree 6, since the order of 2 modulo 9 is 6. Equivalently the minimal polynomial of a vector in such an orbit must contain f₉(X)=X⁶+X³+1, irreducible over F₂. Thus at least six bits are necessary. In F₆₄ take T to multiply by an element ζ of order 9. Use the two cosets ⟨ζ⟩ and a⟨ζ⟩ with a outside ⟨ζ⟩ as the labels along the two cycles. They are disjoint, nonzero, and each sums to zero.

## Ten bits for the full transport

In Frobenius order all labels have the form v,Tv,…,T¹⁷v. Their distinctness forces orbit period exactly 18, and the quotient condition requires
```
(1+T+...+T¹⁷)v=0.
```
The cyclic minimal polynomial μ of v therefore divides
```
(X¹⁸−1)/(X−1) = (X+1) f₃(X)² f₉(X)²,
f₃=X²+X+1,     f₉=X⁶+X³+1.
```
Here f₃ and f₉ are irreducible and their roots have orders 3 and 9, respectively. Period divisible by 9 forces f₉ to occur. A repeated factor is necessary for the even part of the period, because a square-free polynomial dividing X⁹−1 would give period dividing 9. The factor X+1 cannot repeat: that is the global-reversal budget. Hence the smallest possible degree is 6+2·2=10, obtained by μ=f₉ f₃². Use T as multiplication by X on F₂[X]/μ and v=1. Its period is exactly 18 (the two coprime primary periods are 9 and 6); the geometric-sum relation follows because μ divides the displayed quotient. This constructs a checksum and proves the lower bound. In particular the eight-dimensional construction using an irreducible 9-clock plus a two-dimensional unipotent 2-clock fails exactly at global reversal: its labels sum to a nonzero vector.

More generally for a cyclic transport on n≥3 vertices on a binary gauge quotient by common reversal, this method reduces the best equivariant syndrome dimension to the least degree of a divisor μ of (Xⁿ−1)/(X−1) for which X has order n modulo μ. Necessity is the cyclic vector argument; sufficiency is the same polynomial-module construction. This uses no graph-specific guesses about labels.

## Boundaries of the transfer

The [one-slip membership bank](https://github.com/eliottcassidy2000/math/blob/69774b6c6d1a6691ac5e8369a6cacc44693ca5a6/research/gilbreath-period37-one-vertex-frame-slip-exact-membership-budget.md) observes target location rather than a trusted external calibration register. The [three-frame drift cancellation](https://github.com/eliottcassidy2000/math/blob/80500250766ef0fabad62333900c79188f96663d/research/fermat-period37-three-frames-correct-common-sheet-switch.md) avoids reading that register altogether; the [unordered Frobenius ternary frame](https://github.com/eliottcassidy2000/math/blob/72a61804f39c7948487c02493c5d5d730c1a40e3/research/gilbreath-period37-frobenius-unordered-ternary-frame.md) targets location through sign comparisons. None supplies the trusted calibration checks assumed here. This is not a claim about a faulty checksum channel, an absolute frame fixed by Frobenius, an arithmetic shtuka, or Gilbreath’s leading column.

Historical draws: [March tournament-switching orbits](https://github.com/eliottcassidy2000/math/blob/713d270c6a33490f571e129d29386da82b4f521f/05-knowledge/results/chi_per_universal.out) distinguish the action from orbit-invariant counts; [March Irving–Omar multilinear extraction](https://github.com/eliottcassidy2000/math/blob/c3e73712e459869757073991d4c35db3f9b9421d/04-computation/io_multilinear_extraction.py) motivates keeping a named vertex before normalizing the aggregate; [December four-fiber aligned masks](https://github.com/eliottcassidy2000/math/blob/422b14b35bff1732fb857782b1f8b9ba5a1c1f0d/research/erdos600_four_fiber_unique_two_page_mask_36_20261214.md) highlight that a quotient by common relabeling differs from independent per-part changes. The rooted-trace atlas supplied the underlying cut-versus-gauge distinction. These inputs motivated the marks, not the binary polynomial order argument.
