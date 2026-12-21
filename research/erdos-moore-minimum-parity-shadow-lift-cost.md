# Half-step gluing and the 58-odd-site Moore obstruction

**Conditional on a degree-57 Moore graph:** the parity of an integral relation in the +7 and −8 eigenspaces determines two distinct binary sectors. Both have minimum nonzero weight at least 58. If weight 58 actually occurs, the +7 sector costs at least **116 shares per side** to lift and the −8 sector costs at least **145**. Thus no such shadow can occur in a depth-six signed receipt. In the −8 sector depth seven is also impossible. This does not assert that weight 58 is realized or that the graph exists.

## The older triple on one common object

The [old dyadic descent lemma](https://github.com/eliottcassidy2000/math/commit/80010c36954ab135691da90debb1172047d1658d) used the half-step to split even and odd behavior; the [Pythagorean–Petersen atlas](https://github.com/eliottcassidy2000/abstract-structures/commit/75930535c1b6f958a61dfe3fbd8e7d4599343e8c) motivates comparing the two legs in one normed lattice. For integer vectors s,d, the two half-step coordinates (s+d)/2 and (s−d)/2 are integral iff s and d have the same binary shadow. The energy identity
`||(s+d)/2||²+||(s−d)/2||²=(||s||²+||d||²)/2`
does not detect that condition. In a signed integral receipt, separating entries into even and odd sites gives another orthogonal split, but a binary solution on the odd sites still needs an integer extension through the even sites. The extension is the cost computed here. See [atlas bridge](https://github.com/eliottcassidy2000/abstract-structures/blob/970fd3eb9f83486d27be4d9c812fc960aa5934d0/concepts/proof-extraction/parity-legs-and-half-step-gluing.md).

## Both binary sectors lift, but not necessarily cheaply

Let A be adjacency; on centered vectors it satisfies A²+A−56I=0. An integral centered λ-eigenvector reduces to an even-weight binary vector c with Ac=(λ mod 2)c. Conversely, choose any centered integer lift u of c (put equally many +1 and −1 on its support). For the +7 sector use z=(A+8I)u and for the −8 sector use z=(7I−A)u. These are integral centered eigenvectors with exactly the prescribed binary shadow. This proves surjectivity of reduction without any claim that the lift stays on the same support.

## Count common neighbors before lifting

Write S= supp(c), t=|S|, e=e(S), and d_v=|N(v)∩S|. In a diameter-two Moore graph adjacent pairs have no common neighbor and nonadjacent pairs have exactly one. Consequently

    sum_v d_v = 57t,
    sum_v binom(d_v,2) = binom(t,2)−e.

In the −8 sector all d_v are even; binom(d_v,2) ≥ d_v/2, with equality only for 0 or 2. This forces t ≥ 58. At equality e=0 and all d_v are 0 or 2.

In the +7 sector exactly the vertices in S have odd d_v. Subtract one from their degree for the same inequality: binom(d_v,2) ≥ (d_v−1)/2 there, with equality only for 1. Therefore 56t ≤ t(t−1)−2e ≤ t(t−2), since each vertex in S has at least one neighbor in S. Again t≥58. At equality S induces a matching and outside degrees into S are 0 or 2.

## The integer receipt pays for its even leg

On S, write (λI−A[S])z_S=Bz_out, where B is the cross-adjacency matrix. At t=58, each column of B has at most two ones, so ||Bz_out||₁ ≤ 2||z_out||₁. On the independent −8 support this gives ||z_out||₁≥4||z_S||₁. On the +7 matching support it gives ||z_out||₁≥3||z_S||₁, since matching adjacency preserves the ℓ¹ norm. Every z coordinate on S is odd, so ||z_S||₁≥58. Centeredness makes positive and negative masses both ||z||₁/2. The respective lower bounds are therefore 145 and 116. This only excludes the minimum possible odd-support size at those depths, not deeper relations or shallow relations with a different support.

## Petersen check: the cost is attained

View Petersen vertices as 2-subsets of {0,1,2,3,4}, adjacent iff disjoint. Take S={01,02,03,04}, and u=+1 on 01,02 and −1 on 03,04, zero elsewhere. The −2 eigenspace lift (I−A)u has the four original odd coordinates and just two nonzero even coordinates, +2 and −2. Each exterior vertex meets S in two, and only two of their neighbor pairs have equal signs. Its mass is 4, exactly the bound from ||z_out||₁ ≥ ||z_S||₁. This is a literal even-leg/odd-leg test from the degree-three model, with no numerological assumption about the degree-57 case.
