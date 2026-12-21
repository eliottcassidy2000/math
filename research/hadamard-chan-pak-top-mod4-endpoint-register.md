# The top mod-four probe register is indexed by endpoint pairs

Take a labeled n-vertex core (n≥3), leaving every core arc as a Boolean variable, and fix all public vertices and every remaining arc. For each completion write f=(H−1)/2 mod 2, the second bit of its Hamiltonian path count. The Boolean multilinear polynomial for f has degree at most n−1.

In degree n−1, the only possible monomials are undirected Hamilton paths on the core. Two such paths with the same unordered endpoints have identical coefficients. Write w_{ij} for that coefficient. For all public vertices and a fixed border, it is

w_{ij} = [n odd] + (# directed i-to-j or j-to-i paths of length congruent to n mod 2, using at least one internal vertex, all internal vertices public) mod 2.

Thus there are at most binom(n,2) independent top-order linear directions, even though the number of core spanning paths is n!/2. This is an exact compression of this homogeneous layer, not a compression of the entire response.

## Proof

By [Grinberg and Stanley's Rédei–Berge theorem](https://arxiv.org/abs/2307.05569), f is the parity of the directed simple odd cycles. A cycle touching the public side can use at most n−1 variable edges, with equality precisely when it traverses the core in one contiguous spanning path. The top coefficient of its core-edge product is 1 independent of those arcs' orientation conventions. So only the return through the public vertices matters. An entirely core cycle of length less than n loses its leading coefficient when its two orientations are summed (they have the same top monomial). When n is odd, the entirely core n-cycle that closes a given core spanning path contributes 1 to that path's coefficient: exactly one orientation of the omitted edge has constant coefficient 1. Those are all possibilities.

## The public border threshold is sharp for the span

Vectors are over F_2, and wedge means (a∧b)_{ij}=a_i b_j+a_j b_i. For even n, up to two public vertices allow only length-2 return paths, whose coefficients form a cut: each public vertex with core-to-border indicator x contributes x_i+x_j. With one public vertex this spans the n−1-dimensional cut space; with two the span cannot grow. Use three public vertices in transitive order, whose incoming indicator vectors from the core are x,y,z. Then the extra length-4 return term is x∧(1+z), and the short returns contribute the cut of x+y+z. Taking y=x+z cancels the cut; x=e_i, 1+z=e_j isolates the pair {i,j}.

For odd n, zero or one public vertex leaves just the constant all-pairs vector from core cycles. Two public vertices in transitive order yield 1+x∧(1+z) (here 1 denotes the all-pairs vector in the result and the all-ones vector in the input). The same singleton choices and the baseline all-pairs vector span every pair. Consequently full top-layer span first occurs with **two public vertices for odd n and three for even n**. Full span means linear combinations of probes, not necessarily that every target vector occurs as a single probe.

A fixed strong collar may be added without changing f, because its correction is P2. Independently pairing complementary subsets in P2, and using h of every subtournament odd (including h(empty)=1), gives P2 divisible by 4 for every interior of order at least 2.

## Replay checks

Using the [193-mask generator and Hamilton DP](euler-k4-strong-border-six-adaptive-reads.md), the Boolean Möbius transform shows 13 degree-two and 180 degree-three responses, and no degree four. The cubic support contains exactly the 12 undirected core paths, tied in six endpoint pairs. The top coefficient rank is 6 and the whole response rank is 28 (all 22 lower-degree directions plus the six endpoint directions). Independently built and evaluated the proposed public-border singleton basis and baseline at sizes n=3,4,5, with 16, 294, and 9,328 comparisons in all degrees ≥n−1, respectively. No lower-order polynomial certificate or fixed erasure optimum follows from this theorem alone.
