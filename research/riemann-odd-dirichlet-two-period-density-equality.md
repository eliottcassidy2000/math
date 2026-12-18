# At the odd density ceiling, a two-period pole forces two opposite mass defects

Strengthen the [odd/even zero-density bound](https://github.com/eliottcassidy2000/math/blob/c3cbadd7d3ca3b4e6b4213f4ccb01595f385a66d/research/riemann-periodic-dirichlet-zero-density-sharp.md) and the [three-phase arithmetic-mean example](https://github.com/eliottcassidy2000/abstract-structures/blob/22a45652e2df51f45fb0eab2d7c4e41b067d5508/abstract-concepts/periodic-dark-poles-mixed-phase-gcd-compression.md). Suppose p≥3 is odd and the Dirichlet line returns after two mass periods, but not after one. Its zero density reaches (p−1)/(2p) **exactly** on the following mass pattern, with the cut at any zero of the resulting solution:

* Every phase has mass m except the two neighboring phases of one distinguished phase r.
* Those two phases have masses m+δ and m−δ, with 0<|δ|<m.
* The pole is λ=2/m. Over 2p sites the gaps between consecutive zeros are all two except for one gap of four, centered at phase r.

Both the pattern and the boundary qualification matter: a different cut on the same mass word need not start in this zero line.

## The zero word determines the defect locations

Let z_j=1 when x_j=0, on a 2p-cycle. Each antipodal pair {j,j+p} contains at most one zero by the exact two-period line orbit. At the density ceiling there are p−1 zeros, so precisely one antipodal pair is missing. Move that pair to 0,p. For adjacent sites j,j+1 away from these two positions, neither (1,1) nor (0,0) is possible: the first violates recurrence nonadjacency, and the second would give adjacent ones at their antipodes. Hence the two length-(p−1) arcs alternate, with opposite bits.

Because p−1 is even, one missing position has zeros on both sides and is the interior of a two-gap. The other has nonzeros on both sides and is the middle of the unique four-gap. All remaining gaps have length two. The two positions have the same mass phase r.

Every nonzero site interior to a two-gap forces its mass to equal m=2/λ. There are p−2 such positions, with distinct phases: the lone repeated nonzero phase is r, and one copy of it is in the four-gap. Hence the only masses not forced by the two-gaps are the phases immediately before and after its center. With local coefficient a_j=2−λm_j the four-gap has coefficients (a,0,b). Starting that gap at x₀=0,x₁=1 gives x₂=a,x₃=−1,x₄=−b−a. The zero at x₄ thus requires b=−a, and having no extra zero requires a≠0. This is exactly the claimed opposite mass pair.

## Converse

Take the described alternating pattern of short gaps and the long gap, and place the marked phase r at the long gap's center. The local computation gives nonzero interior values (1,a,−1) for a normalized four-gap, and a nonzero value in every two-gap. The outgoing height is unchanged across the four-gap and negated across each of the p−2 short gaps, so it changes sign after 2p. Thus the line returns; it does not return after p because the zero pattern does not. The unique positive and negative defects force the least mass period to be p. For p=3 this specializes to the arithmetic-mean rule.

Together with the [locked band-edge distinction](https://github.com/eliottcassidy2000/math/blob/876e9e925be1edbbc121edea5817bd5f29c3b4e8/research/tournament-clock-locked-phase-sharp-band-edge-distinction.md), this separates the geometry of one-period marks from a genuine two-period oscillation. It is a finite projective transfer classification, not an arithmetic descent theorem.
