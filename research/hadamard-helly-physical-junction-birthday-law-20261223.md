# Physical junction valence has an exact birthday law (pass 130)

Directory 000069; operational technology excluded. Independent consequence of [exact Helly-tree enumeration](https://github.com/eliottcassidy2000/math/commit/2e7c1553246edbaff522e44f1d0e0a5098d04d58). It links the all-order gluing geometry to a universal distribution, rather than treating tree counts as opaque.

Let k be the number of axes, H=sum half-leg lengths (d_i−1)/2, N=H+1 and M=k−1. In a uniformly chosen sharp Helly support, the multiset of junction valences is distributed exactly as M independent uniform balls in N boxes, with each occupied box of load j giving a junction of valence j+1. No dependence on individual d_i except their sum H. This is a distributional law on physical junctions, not on all spanning trees.

Proof: root at line1. As in pass129, the weighted Prüfer word of length k−2 has label probabilities x_i/N, x_1=h_1+1 and x_i=h_i otherwise. The root has one additional child, while other child counts equal Prüfer frequencies. Conditional on the tree, each attachment is independent uniform in its line's allowed x_i marked sites. Consequently the k−2 Prüfer draws may equivalently choose uniform individual slots in the union of N named slots. One extra root slot is uniform among x_1 slots. For the *unlabeled valence histogram* the location of this first ball is immaterial: exchangeability under permutations of all N boxes gives the same distribution as an unrestricted uniform first ball. Each occupied slot is precisely a downward junction (upward slots excluded by construction); j child lines plus their parent give valence j+1.

If a_j counts boxes of occupancy j (including a_0), then sum_j a_j=N and sum_j j a_j=M. Exact probability is

    M! N! / [N^M * product_j a_j! * product_j (j!)^a_j].

In particular J distinct junctions has P(J=j)=(N)_j S(M,j)/N^M. The probability of a single star junction is N^(1−M)=(H+1)^(2−k); probability of all binary junctions is (N)_M/N^M. The expected number of pairs of children sharing a physical junction is binom(M,2)/N, expected triple collisions binom(M,3)/N². The latter counts triples in any occupancy >=3, not only trivalent junctions.

For 3,5,7, N=7,M=2: fully common star with probability1/7 (240 of 1680 support orbit types), two ordinary junctions with probability6/7 (1440 types). For 3,5,7,11 N=12,M=3: J probabilities 1/144, 33/144,110/144. They sum to one; exact counts follow by multiplying 8,709,120.

## Large arity

For pairwise coprime integer axes, the j-th smallest order is at least the j-th odd prime: first j orders contain j distinct prime factors at most that order. Hence H/k² tends to infinity uniformly over all such tuples. One needs only density-zero primes for this: for any fixed set of primes the fraction of integers avoiding their divisibility is the product of (1−1/p) up to vanishing boundary, and these products tend to zero by divergence of the harmonic series and Euler products. Thus p_j/j→infinity. Consequently binom(M,2)/N→0 and every junction is binary with probability tending to one. The exceptional multivalent junctions have exact expected collision count as above, yielding their rarity even without PNT.

In a more general marked-axis-tree model (not asserting the cyclic Helly theorem for noncoprime equal axis orders), N~c M² gives the usual sparse birthday scale: no triple collision w.h.p., pair collision count tends to Poisson(1/(2c)) by factorial moments. That is a separate geometric ensemble from the pairwise coprime cyclic theorem.

## Three archive roots
- [Balanced Walsh marked cell](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-clock-exact-marked-cell-mass-dyadic-deletion.md): project named sites only after counting them.
- [CRT marginal cycle fault budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-clock-marginal-cycle-fault-budgets.md): physical joint bits versus the common marginal.
- [Pollock interval amplification](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/amplifying-width-versus-joining-successive-intervals.md): local joins versus an actual global join.

This is the same named-overlap distinction as Shannon's balanced Gaussian partition second moment, with an exact occupancy law rather than only moments. The first multivalent junction is governed by a birthday collision of physical sites, not by an accidental number match.
