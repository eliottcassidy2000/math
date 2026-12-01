# The 19–20–21 bridge: which structures transport?

This extends the repo's [sixth-cyclotomic/Platonic dictionary](https://github.com/eliottcassidy2000/math/commit/b90021ba71a19266bf0c254b7121a10c96edb4ed),
[18-vertex square-sum transition](https://github.com/eliottcassidy2000/math/commit/211ab1a1c1d1cbc2ab1515142c6c22de5836fdeb),
[101 Paley character calculations](https://github.com/eliottcassidy2000/math/commit/153477e7ee81afab2a290a2b773c86ce8b93455b),
[257 Fermat tournament](https://github.com/eliottcassidy2000/math/commit/9aa6e0836f5c92b6448af240154d639e711ec420), and
[\(\{2,5,7\}\) reciprocal-triple work](https://github.com/eliottcassidy2000/math/commit/7a5cd669d0ec56ffafe2b7cef1fe941dd22cafdb).
The numerical coincidences become useful when they give a map and a test
for when that map can preserve the next layer of structure.

## 1. Two genuine Moore and incidence readings of 20

The dodecahedron has 20 vertices. Its antipodal quotient is literally
Petersen, the degree-three, diameter-two Moore graph. Use the
[generalized Petersen description](https://onlinelibrary.wiley.com/doi/pdf/10.1002/jgt.3190190104)
with two rings on \(\mathbb Z/10\): moves \(\pm1\) in the first,
\(\pm2\) in the second, and spokes between equal indices. Identifying
indices differing by 5 gives \(G(5,2)\), with all three incident edges
of the covering graph descending
bijectively.

The old \(\Phi_6(q)=q^2-q+1\) dictionary is also an exact incidence
count: it is the number of points of a projective plane of order
\(q-1\), if one exists. Equivalently it is one side of the bipartite
girth-six Moore bound at degree \(q\). Starting at an edge, each side
of the depth-two expansion has \(1+(q-1)+(q-1)^2\) vertices; girth six
forbids repeats in the two trees. At equality, any two points see
each other through exactly one line: the \(q\) lines through a point
give \(q(q-1)\) distinct other points, which exhaust the side. Therefore
\(q=3\) gives the seven-point Fano plane, and \(q=5\) the 21-point
plane over \(\mathbb F_4\). The next odd \(q=7\) would give 43 points,
but a plane of order six is excluded by [Bruck–Ryser](https://doi.org/10.4153/CJM-1949-009-2).
Thus the 7 in \(\{2,5,7\}\) can be both the seven-point *output*
from line size 3 over characteristic 2 and the prospective *input*
line size 7 of a failing incidence closure. This does not claim that
the older reciprocal-triple calculation causes the incidence result.
The projective-plane failure at 43 is also not a tournament path gap.

At 21, delete a point of \(\mathrm{PG}(2,4)\) and the five lines through
it. The remaining 20 points fall into five groups of four. The 16
surviving lines meet each group in one point, and every pair from
different groups occurs in exactly one of those lines. Two such
lines always intersect. In coordinates, the groups are the slopes
\(s\in\mathbb F_4\cup\{\infty\}\); the 16 line words are
\((x+sy)_s\), with last coordinate \(y\). This is a small exact
transversal-design control for the repo's Moore branch work.

## 2. The Paley and incidence partitions agree in size, but not in action

The Paley tournament of order 19 is doubly regular. The
[skew-conference border](https://www.sciencedirect.com/science/article/pii/0097316572900982)
adjoins \(\infty\) to identify its 20 indices with
\(\mathbb P^1(\mathbb F_{19})\). The core has entries
\(\chi(y-x)\), with quadratic character \(\chi\). The bordered
skew matrix satisfies \(CC^{\mathsf T}=19I\); \(I+C\) is a skew
Hadamard matrix. This is orthogonality of **signed** contacts,
not the Moore graph's unique unweighted two-step contact.
Projective transformations from \(\mathrm{SL}_2(19)\) preserve the
quadratic character of pair determinants up to row/column sign
switches (rescaling the point representatives accounts for the signs).

In \(\mathrm{SL}_2(19)\) take
\[
A=\begin{pmatrix}0&-1\\1&0\end{pmatrix},\qquad
B=\begin{pmatrix}1&6\\6&-1\end{pmatrix}.
\]
They satisfy \(A^2=B^2=(AB)^2=-I\), and \(AB=-BA\). Their projective
images give a Klein four group. Since \(-1\) is not a square modulo
19, none of its three nonidentity elements fixes any projective point.
It therefore has exactly **five orbits of four**, the same shape as
the five \(\mathbb F_4\) contact groups.

**Obstruction.** No identification of these five orbits with the five
contact groups can make even one of the nonidentity elements preserve
the 16 lines. It keeps every group in place and moves every point.
It would send each line to a line disjoint from it, since in each
group the line's unique point moves. But any two lines meet.
The same argument works in every truncated projective plane:
a group-preserving automorphism of its transversal design must fix
some point. More precisely, the image of any line contains at least
one of its points, and if the line itself moves, it has exactly one
fixed point on it. Thus forcing a uniform free switch in all branches
before testing their shared line ledger is too strong. This is a
restricted transport obstruction, not a nonexistence argument for
the degree-57 Moore graph.

At 101 and 257, the quadratic character gives **undirected** Paley
graphs because both primes are \(1\bmod4\). Their projective line
sizes, 102 and 258, are not even divisible by four, so the same free
Klein-four mechanism cannot apply there. The 257 path label comes
from a different construction: reversing the extreme arc of the
transitive board on 10 vertices gives \(1+2^8=257\).
No prime count or quadratic character identity by itself transfers
that tournament construction to 101.

## 3. The non-unit divisor bridge is rigid

For \(V=20\), the proper divisors sum to \(22\), and the proper divisors
**other than 1** sum to \(21\). This is not the usual quasiperfect
equation and \(21\) is not a Pollock term bound. It is, for example, the
sum of the tetrahedral values 20 and 1. Its third role here is the
projective-plane point count and its fourth a forbidden Chan–Pak label.

More generally, for \(V=2^a p\) with \(a\ge1\) and \(p\) an odd prime,
the sum \(\sigma(V)-V-1\) equals \(V+1\) precisely if
\(p=2^{a+1}-3\). This comes directly from
\(\sigma(V)=(2^{a+1}-1)(p+1)\). The condition admits other bridges:
for instance \(V=104\) also has \(V-1=103\) Paley and non-unit
divisor sum \(105\).

However, **20 is the unique such \(V\) for which \(V+1=q^2-q+1\)
for some integer \(q\ge3\)**, even without asking for a plane.
Indeed \(q(q-1)=2^ap\) splits into two coprime factors. If \(q\)
is odd then \(q=p,\ q-1=2^a\), so \(2^a+1=2^{a+1}-3\) and
\(a=2\). If \(q\) is even then \(q-1=p,\ q=2^a\), so
\(2^a-1=2^{a+1}-3\) and \(p=1\), impossible. Adding incidence
closure, rather than a second prime test, singles out 20.

## 4. Square-sum gates at 18 and the prime boards below 25 and 100

Let \(S_n\) have vertices \(1,\ldots,n\) and one edge for each
distinct pair with square sum. The new contacts at \(18,19,20,21\)
are respectively \(\{7\},\{6,17\},\{5,16\},\{4,15\}\).
The second contact in that entire run comes from square 36, and
the first from 25; their displacement is 11. Vertex 18 lies just
outside the strict inequality \(36<2n\) needed for a legal distinct
pair with sum 36. Thus it is the one-contact boundary before the
two-contact run, not simply the predecessor of the Paley order.
This explains a local change in the contact ledger, not the global
path loss by itself.

Restrict to prime labels. This entire infinite induced graph is
bipartite: odd-prime contacts sum to an even square, so they join
opposite classes modulo 4. Every neighbor of 2 has form \(k^2-2\)
with \(k\) odd and is \(7\bmod8\); put 2 on the \(1\bmod4\) side.
In particular the prime layer can host no odd Moore cycle at all.
The prime population does not determine connectivity or paths:

| Strict cutoff | Prime count | Part sizes | Component sizes |
|---:|---:|---:|---|
| 25 | 9 | 4, 5 | 5, 2, 2 |
| 100 | 25 | 12, 13 | 22, 1, 1, 1 |
| 101 | 25 | 12, 13 | 22, 1, 1, 1 |
| 256 | 54 | 25, 29 | 48, 1, 1, 1, 1, 1, 1 |
| 257 | 54 | 25, 29 | 48, 1, 1, 1, 1, 1, 1 |

At the inclusive 101 step, 101 meets just 43, formerly isolated.
The parts balance at \(13,13\), but the graph stays disconnected.
At the inclusive 257 step, 257 meets 67 and 227, pulling the
isolated 67 into the main component, now of size 50. The parts
stay imbalanced at \(26,29\), which alone rules out a spanning
path. The size 50 is an exact count, not a Hoffman–Singleton
copy (the component is bipartite). This behavior comes from one
common exact rule: for even \(m\ge4\) and prime \(m^2+1\), 2 cannot
be a neighbor because \(m^2<m^2+3<(m+1)^2\). The smaller prime
neighbors have form \(4j(m+j)-1\), \(j\ge1\), from square roots
\(m+2j\) with \(4j(m+j)-1<m^2+1\). At \(m=10\) the candidates
are 43, 95; at \(m=16\) they are 67, 143, 227. This tests actual
contacts as the scale moves, unlike the counts \(\pi(25)\) and
\(\pi(100)\) alone.

## 5. One actual tournament move straddles each hole in the same way

Use zero-based outgoing bitmasks. The following endpoint pairs
each differ by one physical arc, with a fixed Hamiltonian spine
preserved. The ledgers are (directed triangles, directed pentagons,
disjoint pairs of odd cycles).

| Gap | Arc reversed | Lower masks | Upper masks | Ledger |
|---:|---|---|---|---|
| 7 | \(\{0,3\}\) | 30,4,8,18,6 | 22,4,8,19,6 | (2,0,0) to (3,1,0) |
| 21 | \(\{1,3\}\) | 38,4,8,19,39,14 | 38,12,8,17,39,14 | (5,4,0) to (6,5,0) |

Their ordinary path counts are \(5\to9\) and \(19\to23\).
Thus they jump by the very same net correction: one new
triangle and one new pentagon in the ledger, with no change
from disjoint packs. This follows from the
[odd-cycle packing formula](https://arxiv.org/abs/2307.05569),
and the replay also counts Hamiltonian paths directly.
An ordered join of the first move with a directed triangle instead
scales the endpoints to \(15\to27\), still centered at 21, but keeps
a larger step. The six-vertex witness compresses that straddle to
the nearest possible odd endpoints. **There is also a mechanism available at 21 and unavailable at 7.**
On six vertices, reverse \(\{0,5\}\) in
\((54,4,8,19,38,14)\) to get \((22,4,8,19,38,15)\).
The ordinary path counts are again \(19\to23\), but the ledger
is now \((5,4,0)\to(5,4,1)\). No net change in either single-cycle
count pays for the flip; the new disjoint pair pays all four.
Two vertex-disjoint odd cycles need at least six vertices, so this
channel is unavailable on a five-vertex host.

The exact census fixes the Hamiltonian spine, then enumerates all
allowed off-spine flips. The \(5\to9\) transitions first occur
on five vertices and have 14 labeled spine presentations, all
with delta \((1,1,0)\). The \(19\to23\) transitions first occur on
six vertices and have 84 such presentations: 56 with \((1,1,0)\)
and 28 with \((0,0,1)\). These are counts of labeled presentations,
not isomorphism classes. This is a precise local-to-composite
transition at the two gaps, not an explanation of their exclusion
or a proof that no additional gaps exist.

Run [the exact replay](replay.js) with Node.
