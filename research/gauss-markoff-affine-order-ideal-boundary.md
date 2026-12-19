# Markoff–Hurwitz beyond the chain: the affine boundary is an order ideal

Extends the marked-torus transport in [Abdón–Oliveira–Capaverde–Pérez–Privitelli, §5](https://arxiv.org/html/2612.27711v1#S5), in an order-ideal direction rather than a new criterion for a torus transport.

Let P be a finite named poset of size n, with positive exponents d_ij for i ≤_P j. Put M_j(x) = ∏_{i≤_P j} x_i^d_ij. Suppose gcd(d_jj,q−1)=1 for all j. The chain recovers fully triangular support; the antichain gives diagonal support. A linear extension gives a triangular substitution y_j=M_j(x) which is bijective on the torus, because each last coordinate can be solved uniquely given its predecessors. Thus the entire named torus law of these n terms is independent of P. A mixed term with all-coordinate support transports through the inverse as a Laurent monomial; represent each exponent modulo q−1 by a positive integer to get a polynomial mixed term with the same full support.

## Exact affine law

Write J(P) for the set of order ideals and b(I)=|min(P\I)|. For every named vector y whose nonzero coordinates form I, the size of its affine fiber is exactly

    q^(n−|I|−b(I)), if I is an ideal; zero otherwise.

Indeed, active monomials form an ideal. If the active ideal is I, all variables in I are nonzero, every minimal missing variable is forced zero, and all others outside I are free: every missing j lies above a minimal missing variable. Inside I a linear extension solves the named nonzero values uniquely, by the unit diagonal hypothesis. In particular, the named affine image recovers the order itself: i≤_P j iff every realizable support containing j also contains i. This is an exact deletion dictionary, not just equality of numbers of points.

For nonzero a, a_j, write N_tor for the full-torus count of a+Σ a_j M_j minus an optional all-coordinate mixed term. The complete affine count is

    N_aff = N_tor + Σ_{I proper ideal} q^(n−|I|−b(I)) Z_|I|,
    Z_s = ((q−1)^s−(−1)^s)/q.

The mixed term vanishes on every proper ideal. Absorb nonzero coefficients in the free nonzero term values and count sums to any nonzero target. The recursion Z_0=0, Z_s=(q−1)^(s−1)−Z_(s−1) gives the displayed formula. Thus transporting even the mixed torus term never requires redoing the lower-dimensional boundary counts.

## How early can the affine counts differ?

Suppose n≥3 is fixed and two such models have the same full torus count. Then

    N_aff(P)−N_aff(Q) = (1[Q has a least element]−1[P has a least element]) q^(n−2)
                         + O_n(q^(n−3)).

Partition by zero-coordinate set, not by term-support. On the stratum with just coordinate v zero, the active terms are indexed by P\↑v, of size s. If s>0 there are exactly (q−1)^(n−1−s) Z_s solutions, which is q^(n−2)+O_n(q^(n−3)); if s=0 there are none. The latter case says exactly that v is least. With two or more zeros, a stratum with s>0 contributes at most (q−1)^(n−|zero set|−1), by solving for the last active term value. Strata with s=0 have no solutions. The full-torus terms cancel. The leading coefficient is sharp: take chain versus antichain, x-exponents all 1, and no mixed term. Both have the same entire torus law for every q. For n=2 the chain has q−1 affine solutions and the antichain has q, exactly. For n=3 the counts are q²−q+1 versus q².

## Archive transfers

* Chorded Young staircase: the boundary is not its area. The ideal I fixes a forced-zero frontier min(P\I) and a free region beyond it; its weight depends on both size and frontier.
* Ferrers guarded address: write the coordinate zero mask, then forget all bits past the first missing mark along each chain. For a chain there is one first miss; for a branching order there is an antichain of first misses. The exponent n−|I|−b(I) is the exact number of free field entries.
* Tournament metagraphs: the transitive tournament supplies the chain chart. On more general acyclic comparison diagrams, retaining predecessor closure and marked zero faces replaces retaining only the torus count. A cyclic tournament is not itself one of these posets; no claim about unmarked Hamilton counts or Chan–Pak follows.

Exhaustive replay: for q=2,3,5,7, n=1,2,3,4, generate every forward-edge mask on [n], close transitively, use M_j=∏_{i≤j in P}x_i, and compare the formula with the direct number of zeros of 1+Σ M_j. All 300 field/size/mask cases agree (including repeated closures).
