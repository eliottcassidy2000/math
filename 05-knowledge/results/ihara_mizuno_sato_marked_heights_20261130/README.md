# Prime-cycle zeta versus exact tournament height

**Status:** explicit five-site identification, an all-order strong
cospectral lift, and an exact support-sensitive zeta readout. No equivalence
with the classical Riemann hypothesis and no Chan–Pak coverage theorem.

## 1. What the graph Riemann hypothesis says

For the [Ihara zeta of a finite connected undirected (q+1)-regular graph](https://mathweb.ucsd.edu/~aterras/heatblasted.pdf),
q>1, the nontrivial factor for an adjacency eigenvalue lambda is
1-lambda*u+q*u^2. Its roots lie on |u|=q^(-1/2) precisely when
|lambda|<=2sqrt(q). Excluding the trivial modes (including the negative
one in the bipartite case) gives the Ramanujan criterion. This uses the
paired roots of that quadratic; arbitrary directed adjacency matrices
have no reason to obey the same functional symmetry.

For a tournament, [Mizuno–Sato's directed zeta](https://doi.org/10.1016/S0024-3795(01)00318-4)
is Z_T(u)=1/D_T(u), where D_T(u)=det(I-uA_T). A primitive directed
closed walk is a cyclic word that is not a proper power; it may revisit
vertices. There are no reverse arcs to backtrack along in a tournament,
so the non-backtracking condition is automatic. The formal Euler product
gives

    log Z_T(u)=sum_(k>=1) tr(A_T^k)u^k/k,
    pi_T(k)=(1/k) sum_(d|k) mu(d) tr(A_T^(k/d)),

where pi_T(k) counts primitive directed closed walks up to rotation of
length k, not simple cycles or Hamilton paths. This is a literal prime
cycle analogue of logarithmic differentiation and Möbius inversion.

For an aperiodic strongly connected example, with simple Perron
root rho>=1 and all other eigenvalue moduli at most sigma<rho,
one has for k>=2

    |pi_T(k)-rho^k/k|
       <= ((n-1)*sigma^k + n*tau(k)*rho^(k/2))/k.

Indeed d=1 has error bounded by the sum of other eigenvalue powers,
and every d>=2 has k/d<=k/2. This is a spectral error on the
*right* variable for the Euler product, namely walks of length k.

The [Gauss circle problem](https://arxiv.org/abs/2305.03549) is another
aggregate observer: its exact jump at squared radius m is the number
of lattice points of norm squared m. A radial shell count does not
report which angular sites carry a mark. Likewise even the **exact**
walk-length distribution pi_T does not know how those cycles overlap.
The next section makes that information gap quantitative, rather than
identifying the two discrepancy problems.

## 2. Strong tournaments, identical zeta, exponentially different heights

Let W_A(u)=1^T(I-uA)^(-1)1. For an n-site tournament the coronal
W_A is already determined by D_A. Indeed A^T=J-I-A, so the determinant
lemma gives

    (1+u)^n D_A(-u/(1+u))
      = det(I-u A^T+uJ)
      = D_A(u) (1+u W_A(u)).

Take the canonical two-site gate Gamma(T): a->b, b->T, T->a.
It is strong for nonempty T. A two-by-two Schur complement on a,b
yields

    D_Gamma(T)(u)=D_T(u) (1-u^3 W_A(u)).

Consequently this operation preserves equality of the full primitive
walk zeta, even when made around several ordered components.

For the Hamilton readout, define
F_2(T)=sum_(S subset V) H(T[S]) H(T[V\S]), empty H=1. Then
H(Gamma(T))=H(T)+F_2(T) by the
[outer one-arc cut rule](../adaptive_eighth_wedge_blue_persistence_20261130/README.md).
Both H and F_2 multiply under ordinal join; for F_2 split the
chosen vertex subset in each block, and paths concatenate in order.
An ordinal singleton has H=1, F_2=2.

The [prior one-arc cospectral witnesses](../affine_moore_spectral_limits_chanpak67_20261130/README.md)
on seven vertices have the following outgoing bitmask rows:

    A: (26,108,121,112,98,65,1)     (H,F_2)=(67,1052)
    B: (26,108,121,112,66,81,1)     (H,F_2)=(73,1088).

They share D=1-9u^3-13u^4-17u^5-10u^6-2u^7 and differ on just {4,5}.
Append r ordinal singletons to each and then take Gamma. For **every
order r+9**, the resulting two strong tournaments still differ on
one arc, have identical Mizuno–Sato zeta, and have exact height gap

    6+36*2^r.

At order nine the counts are 1119 and 1161. Alternatively, join k
copies of A (or B) in order before applying Gamma. The two resulting
strong tournaments have the same zeta and counts
67^k+1052^k versus 73^k+1088^k. The ratio is at least
(1088/1052)^k/2. Consequently a scalar estimate from just (order,
univariate zeta), with no marked data, cannot have relative error
bounded uniformly by any fixed constant less than 1 across all
strong tournaments: for two possible positive values x<y, the
best common estimate has max relative error at least (y-x)/(y+x).
This is substantially stronger than saying rounding sometimes fails.

Both examples also have the same underlying undirected complete
graph, which is Ramanujan (all nontrivial adjacency eigenvalues
are -1). That naive use of the Ihara criterion is thus doubly blind:
it discards orientation before one even measures cycle overlaps.

## 3. A nontrivial Ramanujan lift also fails to distinguish height

Use the two order-19 doubly regular tournaments from
[Brendan McKay's catalogue](https://users.cecs.anu.edu.au/~bdm/data/digraphs.html)
([data](https://users.cecs.anu.edu.au/~bdm/data/drtourn19.txt), reused under
CC BY 4.0). The replay checks both literal inputs have AA^T=5I+4J,
then counts their Hamilton paths exactly:

    1,172,695,746,915        versus        1,172,732,961,771.

Both have D_T(u)=(1-9u)(1+u+5u^2)^9, since on the centered subspace
A^T=-I-A and AA^T=5I. Now construct the **bipartite incidence
graph of actual arcs**: split each tournament vertex into a left
and a right copy, with edge left i to right j when i->j. This is
not the trivial forgetful complete graph. The graph is 9-regular
on 38 vertices. Its adjacency eigenvalues are the signed singular
values of A, hence +/-9, each once, and +/-sqrt(5), each 18 times.
The simple top eigenvalue gives connectedness. All nontrivial
eigenvalues satisfy the Ramanujan bound 2sqrt(8). The two graphs
therefore share the **same Ramanujan Ihara zeta**, not merely
the same pass/fail critical-circle verdict, as well as the
same Mizuno–Sato zeta of the originating tournaments.

This gives an obstruction on the user's proposed spectral bridge
even inside a class where the undirected graph RH holds and the
arc incidence graph was built directly from the tournament.

## 4. What marks repair the collapse

Work in Q[x_v]/(x_v^2 : v in V), and put X=diag(x_v).
Unlike substituting all x_v=u in the ordinary polynomial, this ring
kills a repeated vertex. In

    -log det(I-X A)=sum_(k>=1) tr((XA)^k)/k

only directed simple cycles survive, once per rotation class after
the division by k. Subtract its value at -X to select twice the odd
ones, then exponentiate. This gives the exact support-marked readout

    H(T) = [prod_v x_v] prod_v(1+x_v) det(I+XA)/det(I-XA).

Indeed an individual odd cycle contributes 1+2*its monomial,
overlapping cycles have product zero, and the remaining vertex
factors are singleton choices. This is the
[Grinberg–Stanley expansion](https://arxiv.org/abs/2307.05569)
and the [repo's vertex-marked determinant](../two_history_tournament_abc_fixed_point_20261130/README.md)
seen as an Euler product with exclusion at a vertex. Uniform
cycle length specialization cannot perform that exclusion.
An equivalence proving Chan–Pak from the Riemann hypothesis would
need a theorem about this marked selection or another witness
mechanism, not just a prime-cycle error bound. The
[verified classical RH statement](https://leanprover-community.github.io/blog/posts/riemann-hypothesis/)
does not supply such a bridge; an implication from it here would
still have to prove Chan–Pak's missing positive direction.

## 5. The mod-4 twins really do exit to the 11- and 13-slot nodes

Use lexicographic pair bits, set bit meaning reversed. In the
[probe-twin example](../modular_flip_and_window_observability_20261130/README.md),
masks 22 and 51 start in the **same ordinary class**, canonical mask 5,
and each has H=3. They are a directed triangle placed between an ordinal
source and sink; the labelled triangle is differently placed. They
agree at all **exact** one-flip counts and at all mod-4 probes of
weight <=2. Apply the same three flips, mask 26, i.e. {0,2},{0,4},{1,2}:

| start | target | H | simple cycle counts at lengths (3,4,5) |
|---:|---:|---:|---|
| 22 | 12 | 11 | (4,4,1) |
| 51 | 41 | 13 | (4,3,2) |

The two targets have the same labelled score vector (2,3,2,2,1).
They are self-converse, checked by relabeling, and rigid: the
automorphism group acts freely on Hamilton words, so its size
divides H and 5!, forcing one for H=11 or 13. Thus these are
exactly the named 11- and 13-slot merged nodes. The three flips
do not by themselves constitute a native blue/black line, whose
definition requires a path presentation and complete free-bit
complement. There are independent native black incidences between
the two nodes: in the six-coordinate path board the two pairs
are (13,50),(19,44), swapped by the reflection.

At order five no two odd cycles can be disjoint, so the one
extra pentagon accounts for the +2 with triangle counts unchanged.
The scalar zeta **does** see this particular exit; D_13-D_11
is u^4-u^5. The higher-order pairs in Section 2 show why that
successful five-site zeta test cannot be generalized into a
universal ordinary-count decoder.

Run node replay.js for the five-site masks and gated zeta controls
at orders 9 through 13 (exact determinant coefficients from traces), and
the two order-19 Ramanujan lifts (exact integer subset-DP, with every
arithmetic addition checked for safe integer representation).
