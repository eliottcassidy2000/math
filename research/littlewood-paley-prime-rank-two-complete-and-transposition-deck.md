# Prime Paley rank-two trades are exactly transpositions, with two exact deck clocks

2026-12-23. Combines Fermat's prime Fourier support bound, Neményi's
[conference rank-two rectangle](https://github.com/eliottcassidy2000/math/commit/6595bce594eacb9a3ccbdf818c1bce80404adae7),
and the December [doubly regular tournament tripartite trade classification](../05-knowledge/results/heraclitus_doubly_regular_rank_two_tripartite_trade_20261212.md).

**New theorem.**
* For a Paley conference graph on prime p=4k+1, k>=3, every
  nonzero rank-two difference to another conference graph on the same
  labeled vertices is a single transposition of vertices.
* For a Paley tournament on prime p=4k+3, k>=1, every nonzero
  rank-two difference to another doubly regular tournament is also
  a transposition.
* The monochromatic-triangle deck Hamming distance under a transposition
  in ANY conference graph of order 4k+1 is exactly 6k(k-1).
  The directed-triangle deck Hamming distance under a transposition
  in ANY doubly regular tournament of order 4k+3 is exactly 6k(k+1).
  These are exact, not just lower bounds.

Paley(27) is known to admit nontransposition rank-two trades; the prime
assumption matters. These rank-two results do not settle the minimum
deck distance over higher-rank trades, Chan–Pak, or unrestricted #151.

## 1. Prime uncertainty applies to both real and skew Seidel planes

Let S be the centered sign matrix, and D the difference of two
adjacency matrices (scalar multiples do not affect rank).
The equation S^2=nI-J for symmetric conference, or S^2=J-nI
for skew doubly regular, and equal identity for S' imply im D is
S-invariant by expanding (S±2D)^2. It is centered, and is supported
on the t touched vertices. The restriction therefore has an eigenvector
with eigenvalue ±sqrt(n) or ±i sqrt(n), supported on those t vertices.

For prime Paley n=p, the eigenspaces are precisely the Fourier spans
of the two nonzero quadratic-character frequency classes, each
(p-1)/2 dimensional. By [Tao's prime cyclic uncertainty bound](https://arxiv.org/abs/math/0308286),
the eigenvector requires t >= (p+3)/2.

In the symmetric case the rank-two complete signed rectangle has
positive even shores a,b and p=x^2+ab where x is odd, |x|<=min(a,b)-1.
If a,b>=4, (a-4)(b-4)>=0 gives

    a+b <= ab/4+4 <= (p-1)/4+4 < (p+3)/2

for p>=13. This contradicts the support threshold. Hence a=2 or b=2.
Then x=±1 and the other shore has size (p-1)/2. In the two-site shore
the signs are opposite; its rows agree outside the touched set and
differ on every vertex of the other shore. Reversing the entire
rectangle is exactly exchanging those two named vertices. (The
diagonal-edge is unchanged.)

In the skew case write the three odd positive shore sizes a,b,c with
ab+bc+ca=p and t=a+b+c from the tripartite rank-two classification.
The elementary identity

    p-2t+3 = (a-1)(b-1)+(b-1)(c-1)+(c-1)(a-1)

is nonnegative and is nonpositive by prime uncertainty. It must be
zero: at least two shores are singleton. The existing tripartite
converse proof identifies this case exactly with their transposition.

For a nonsquare symmetric conference order n, a further observation:
the rational space im D is a module over Q(sqrt(n)), by S^2=nI there.
Its dimension (rank D) is even. Thus every nontransposition trade
for prime Paley has rank >=4, not just >=3. The quantitative
full-minor uncertainty bound of Fermat consequently gives its
touched support at least (p+5)/2; this sharper support statement
uses Chebotarev's Fourier minor theorem, not merely the one-vector bound.

In either prime case the rank-two neighbor count is exactly binom(p,2)
on the labeled board (also modulo global reversal). Distinct
transpositions cannot produce the same competitor: their product
has support <=4, whereas an automorphism moving a named vertex
must move all of its row-disagreement ports with its image.
In conference graphs those two rows disagree on 2k other vertices,
so support >=2k+2>=8. In doubly regular tournaments they disagree
on 2k+1 other sites: a three-cycle support cannot account for this
when k>=1, and the only other product of two distinct transpositions
is a double transposition, an involution, impossible as a tournament
automorphism (the edge between either swapped pair would reverse).
If two resulting graphs were complements, the product has at
least two fixed vertices, whose connecting edge cannot reverse.

## 2. Exact symmetric deck distance

Let G be conference SRG(4k+1,2k,k-1,k), and take exchanged sites u,v.
By global color complement, assume uv is red. Split other sites into
A (common red neighbors, k-1), B (common blue neighbors,k),
C and D (the two disagreement banks, each k).
For a site w in A let A_w,B_w,C_w,D_w be its red neighbor counts
within those four sets. The common-red-neighbor identities for
pairs (u,w),(v,w), and the red degree, give

    A_w+C_w=A_w+D_w=k-2,
    A_w+B_w+C_w+D_w=2k-2,
    hence B_w=A_w+2.

For w in B, the corresponding identities give
A_w+C_w=A_w+D_w=k and total 2k, hence B_w=A_w.
Summing the same red A--B edge count from each direction yields

    2 E_red(B) = 2 E_red(A)+2(k-1).

Therefore c_R=E_red(A), c_B=E_blue(B) satisfy

    c_R+c_B = binom(k,2)-(k-1)=binom(k-1,2).

Every vertex has k(k-1) red triangles through it and as many blue.
All triangles containing both exchanged vertices are unchanged
as named supports. The k-1 red triangles through uv remain.
An old red triangle through u but not v survives iff its other
two vertices form a red edge within A; similarly each old blue
triangle survives through B. Hence old destroyed marks number

    4k(k-1)-2(k-1)-2(c_R+c_B) = 3k(k-1).

The competitor has equal-size mono support, so Hamming distance
is twice this, namely 6k(k-1). Direct Paley-prime replay at 35
orders from 13 through 397 agrees with c_R+c_B=binom(k-1,2),
although the separate two counts vary with the prime.

## 3. Exact skew directed-triangle deck distance

For a doubly regular tournament of order n=4k+3, choose u->v.
Other sites split as A common outneighbors (k), B common inneighbors
(k), C=u->w->v (k), D=v->w->u (k+1).
For w in A, count outneighbors within each of the four sets
as A_w,B_w,C_w,D_w. The doubly regular common-outneighbor and
outdegree equations give

    A_w+C_w=A_w+D_w=k,
    A_w+B_w+C_w+D_w=2k+1,
    hence B_w=A_w+1.

Thus the number of arrows A->B is k+binom(k,2)=k(k+1)/2.
Every vertex belongs to (2k+1)(k+1) directed cyclic triangles, since
each outgoing arrow is in k+1 of them. Of these k+1 contain the
other exchanged vertex and do not change as named supports.
An old cyclic triangle through u but not v remains cyclic exactly
when its other sites form an arrow A->B. Hence the number of
destroyed directed-triangle marks equals

    2[(2k+1)(k+1)-(k+1)-k(k+1)/2] = 3k(k+1).

Equal deck sizes give distance 6k(k+1). The sign reversal of the
two k±1 factors is the actual regular-graph versus tournament
distinction, not a numerological identification.

## Archive splices

- [October graph-Pythagorean arithmetic probe](../04-computation/graph_pythagorean_20261018_arithmetic_probe.py):
  its conference arithmetical identity becomes a sharp support
  inequality, while the skew case has the distinct tripartite formula.
- [Fourier uncertainty/Hamilton path probe](../04-computation/fourier_uncertainty_H.py):
  the product support bound is tightened to prime additive support
  for the marked spectral plane.
- [December rank-two DRT geometric trades](../05-knowledge/results/heraclitus_doubly_regular_rank_two_tripartite_trade_20261212.md):
  the nontransposition 27 microcosm becomes an exact contrast with
  all prime Paley boards. The rank-two branch on prime orders is
  fully decoded without case enumeration.

A useful next question is what minimum rank >=4 allows at prime powers,
or whether higher-rank prime Paley trades can have a deck distance
smaller than the exact transposition clock.
