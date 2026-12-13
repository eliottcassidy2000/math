# Clustered XOR menus save a log-log term in fixed-menu coverage

This is a different design choice from the [subspace clique menu](https://github.com/eliottcassidy2000/abstract-structures/commit/ae0ecb96e66a8d034f802d5b9ee9942c9a3ffd76)
and the [bounded-overlap Sidon menu](https://github.com/eliottcassidy2000/math/commit/23ba570e3e41d3883f0c596180e210bb3770f683).
A coset *outside* a subspace gives a complete bipartite dependency
block. This clusters failures and shifts the threshold by log₂ R
for N=2^R. The threshold below concerns menus fixed before the
code word is drawn, not adaptive choice of the menu.

As before take a uniform odd-size middle-layer word on F₂^R,
with any prescribed XOR syndrome. Require at least q same-color
partners per address for fixed q≥1.

## Universal lower threshold for a fixed degree

Let D be any fixed menu of d distinct nonzero differences, with
d=R+O(log R), and let Z count addresses with fewer than q
same-color neighbors. Put

    p_d=2^(−d) Σ_(j<q) binom(d,j),   μ=Np_d.

In the fair independent model E Z=μ. For one center x and
shift h≠0 put t=|D∩(D+h)|. The sum of t over all nonzero h
is d(d−1). At most O(d²) shifts have intersecting closed
neighborhoods; among these at most O(d) have t≥d/2.
On a high-overlap shift simply bound joint probability by p_d.
On a lower-overlap shift, expose x's closed neighborhood and
then fix y's color if still unknown. At least d−t−1 of y's
neighbors are still unexposed. Their independent bits give
conditional bad probability at most
O_q(d^(q−1)2^(−d/2)). Therefore the total dependent contribution
per center is O_q(dp_d), while disjoint neighborhoods give
exact product probabilities. Thus Var Z=O_q(dμ) in the fair
independent model.

Under fixed middle-layer weight and prescribed syndrome
the one- and two-neighborhood pattern probabilities differ
from their independent fair values by a factor
1+O(d²/N)+O(2^(−N/3)). This is the same local conditioning
estimate as in the earlier Poisson proofs: use the
falling-factorial estimate for weight and the balanced-character
bound for syndrome, since only O(d) positions are exposed.
It holds uniformly over all menus and patterns. It transfers
the foregoing variance bound with an added O(d² μ²/N).
Consequently if μ/d tends to infinity, coverage probability
tends to zero, uniformly over fixed menus. In particular this
happens at

    d ≤ R + (q−2) log₂ R − ω(1).

This is not a union bound over menus selected after exposure.

## A coset menu reaches this scale

Take a subspace U of size d (a power of two), and any a outside U.
The menu D=a+U gives disjoint copies of K_(d,d): each coset
x+U is paired with x+a+U. In one such component a nearly
monochromatic shore is a possible failure source, meaning
it has at most q−1 of one color. It produces a bad vertex
exactly when the opposite shore has at least one vertex of
that minority color. The probability that it does not is
2^(−d) conditional on the first shore. Both shores being
nearly monochromatic is of smaller order. Thus the
component failure probability is

    (4+o(1)) 2^(−d) Σ_(j<q) binom(d,j).

There are N/(2d) components. Apply factorial moments to their
failure events. Independently the components are disjoint;
conditioning the weight and syndrome preserves the relative
probability on any fixed number of components by the same
O(d)-site estimate. Hence in the bounded-parameter window
the number of bad components is asymptotically Poisson with

    Λ_N = (2N/d)·2^(−d) Σ_(j<q) binom(d,j).

In particular the coverage probability is e^(−Λ_N)+o(1).
The window lies at d=R+(q−2)log₂ R+O(1), attainable along
the allowed power-of-two degrees by choosing R accordingly.
For q=1 and d=R−log₂ d+c the parameter is 2^(1−c)+o(1).
At ordinary degree d=R, on admissible subsequences the
coverage probability now tends to one, not a fixed
nontrivial constant: almost all failed addresses arrive
in rare clusters of size comparable to d.

This closes the second-order threshold for fixed-menu
coverage along admissible coset sizes. It does not
establish a physical-helper optimum or a general
Erdős #600 extremizer statement.
