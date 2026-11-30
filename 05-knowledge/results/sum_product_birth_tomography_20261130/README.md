# What the birth of a sum or product graph tells us

This follows the earlier [1–3 hinge](../session316_hinge_and_signed_repairs_20261113/SQUARE_SUM_HINGE.md),
[small edge families](../session147_square_sum_20261103/unicyclic_audit/REPORT.md),
and [first-25 growth work](../session132_fractran_tournament_recursion_20261031/prime_graphs/PROOFS.md).
The key difference is **recording how many edges arrive** versus
**recording which endpoints those edges attach to**.

## 1. The switch at 1–3 and 2–4 is a swap of sum layers

For a set S of positive integers, define the sum graph on [1,n]
with distinct i,j adjacent iff i+j belongs to S. Write f(s)
for its membership bits (s≥3, the visible sums). Then
~~~
1–3 reads f(4),    2–4 reads f(6).
~~~
For squares the readings are 1,0; for even perfect numbers
they are 0,1. The edges are not literally equal: they are
adjacent probes along the first fixed-gap line. In fact the
gap-two edge k–(k+2) always reads f(2k+2), so moving the probe
one place scans every even sum. In the square graph, earlier
work shows that the present edge 1–3 can serve as a reflection
hinge, but can later be unused by all spanning paths: layer
membership and eligibility are genuinely different measurements.

Each allowed sum s is a matching with reflection i↦s−i.
Its births occur once at each n in
~~~
                     floor(s/2)+1 ≤ n ≤ s−1.
~~~
If it is observed as an entire edge layer instead, its first
and last birth and its eventual edge count (floor((s−1)/2))
all reveal s. The full labelled graph at order N reads exactly
the bits on [3,2N−1], because every integer in that range is
a sum of two distinct vertices in [1,N]. Below 3 the loopless
sum graph is intrinsically blind. A nested graph with the
inclusion maps retained also supplies the labeling, by time of
arrival. Abstract snapshots without inclusion maps are a
different inverse problem.

## 2. A binary tree is the exact ambiguity of birth counts

Let d_n=|E(G_n)|−|E(G_(n−1))|, the number of older neighbors of n.
Then d_2=f(3) and, for n≥3,
~~~
d_n = Σ_(n<s<2n) f(s),
d_n−d_(n−1) = f(2n−2)+f(2n−1)−f(n).
~~~
Thus, on putting m=s−2, the difference h between two indicator
sequences having the same birth stream satisfies h(1)=0 and
~~~
                         h(m)=h(2m)+h(2m+1).
~~~
Conversely these equations imply identical streams by induction.
The shift by two is essential: this is the binary tree of
sum labels, not the binary digit expansion of a Hamilton path.

**Exact uniqueness criterion for a specified S.** Its birth
stream is ambiguous iff there is a sibling pair of binary-tree
vertices with an infinite descendant ray entirely in S on one
side and a ray entirely outside S on the other (interpret each
m as s=m+2). To see necessity, take a shallowest nonzero h.
Its parent is zero, so the two siblings have opposite signs.
A ±1 parent has a child with its own sign; keep following it
on each side. For sufficiency exchange membership along the
two rays. Every altered vertex balances its single altered
child, and the two signs cancel at their common parent.
This classifies existence of a collision, not just a linear
overcount that allows nonbinary data.

For example the distinct sets
~~~
{2+2^(j+1): j≥0},      {2+3·2^j: j≥0}
~~~
have exactly the same edge counts at **every** graph order.
Nonetheless their degree multisets already differ at order 9,
so even the unlabelled graph is not determined by the stream.

There is a cheap repair that directly uses the original
1–3, 2–4 probes. In addition to d_n, report the one gap-two
bit at (n−2,n) for every n≥3. This gives f(2n−2). Then the
recurrence gives f(2n−1) from the already known f(n).
From births through order N it recovers all bits through 2N−1,
the whole visible window of the labelled graph.

### Squares and primes need no auxiliary bits in the infinite limit

The uniqueness criterion rules out even an unknown alternative
sequence that mimics all growth counts of the squares or primes.

- An infinite ray of squares cannot contain an even square:
  the children 2s−2 and 2s−1 of a multiple of four are 2 and
  3 modulo four. Hence an all-square infinite ray would have
  to follow only odd children, s_j=1+(s_0−1)2^j. If each s_j
  were an odd square r_j², one of r_j−1,r_j+1 has valuation
  one at 2 and the other has valuation at least j−1.
  This forces r_j+1≥2^(j−1), contradicting its O(2^(j/2))
  growth. No such ray exists.
- An all-prime ray likewise consists of odds (the visible
  sums start at 3), and only the odd child 2s−1 is possible.
  Then s_j=1+(s_0−1)2^j is a larger multiple of the prime s_0
  whenever j is a positive multiple of the order of 2 modulo
  s_0. So that ray also fails.

These are infinite uniqueness results, not a claim that
a finite list of birth counts alone fixes all its visible bits.

## 3. The even-perfect sum graph is a forest; its product graph is a star forest

Whenever successive allowed sums grow by a factor at least two,
their birth intervals are disjoint and separated by a zero
arrival. At most one edge enters at each vertex, so every
prefix is a forest. The intervals are read off directly from
the runs of ones; each right endpoint plus one is its sum.
This applies to the even perfect numbers and separately to
the Cullen and Woodall values (ignoring the invisible 1 and
2 and counting candidate values, not just prime hits).

Indeed the Euclid–Euler theorem writes every even perfect number
as 2^(p−1)M_p with M_p=2^p−1 prime; the expression more than
quadruples when the exponent is advanced by one. See this
[Euclid–Euler proof](https://doi.org/10.1080/00150517.2025.2540628).
The first sum layer is 6, with edges 2–4 and 1–5, born at
orders 4 and 5. This proves the forest assertion without
assuming there are infinitely many even perfect numbers.
Allowing odd perfect numbers, if any, is a different graph
and the forest proof here does not cover it.

For the product graph (edge i–j iff ij belongs to S), the
same perfect number gives exactly the factor pairs
~~~
                { 2^i,  2^(p−1−i) M_p },     0≤i≤p−1.
~~~
The second endpoint is always larger and its odd part M_p
determines its unique possible edge. Thus the entire graph
is a union of disjoint stars centered at powers of two
and isolated vertices. The **same** integer sequence gives
reflection forests in addition, divisor stars in multiplication.
By contrast for square products the components are cliques
indexed by the squarefree kernel: ij is square iff the two
kernels agree. Prime products give just a star at 1.
The sequence and the operation have to be supplied separately.

## 4. The binary ambiguity also occurs in a genuine product graph

In general the product birth count at n is Σ_(1≤i<n) f(in);
fully labelled edges from 1 read each product n≥2. A product
m is first visible at the smallest larger member of a distinct
factor pair, if one wants to optimize the graph order instead
of using the star at 1.

To obtain the exact analogue of the sum ambiguity, restrict
the allowed products to powers of two. Edges then only join
powers of two as well. At vertex 2^j the earlier endpoints
are 2^i for 0≤i<j. If b_k is membership of the product 2^k,
the birth count reads the window j≤k≤2j−1. The difference
of successive counts gives b_(2j)+b_(2j+1)−b_j, with the
initial count at vertex 2 reading b_1. Therefore the same
binary sibling-ray switch on **exponents** gives distinct
product sets with identical arrival counts at every natural
vertex. One can take powers of two with exponents respectively
2^(j+1) and 3·2^j, j≥0. Outside this restricted support,
products retain their own divisor geometry rather than the
additive interval clock.

The reusable procedure is to keep the target predicate,
arrival observable, and overlap data as three different
objects. Exact recurrence inversion can show when a scalar
growth clock already determines the target, when it cannot,
and what small extra mark restores it.

Replay: [check.js](check.js), [receipt](receipt.txt).
