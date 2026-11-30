# Square-sum realizations of the divisor-balance boxes

**Status:** elementary proofs, with finite exact minima separately indicated.
No priority claim.

## 1. What the bridge must preserve

The inherited [divisor classification](../divisor_layers_pair_geometry_20261004.md)
says F=S+U precisely for p, p^3, p^2qr (distinct prime labels). Here F
counts proper nontrivial divisors, S those that are squarefree, and U
those that are prime. Prime and squarefree are not disjoint. Use cover
edges (one added prime factor), not all divisibility edges:

| shape | whole cover graph | proper nontrivial induced graph |
|---|---|---|
| p | two-vertex chain | empty |
| p^3 | four-vertex chain | one edge |
| p^2qr | P3 times P2 times P2 | the same box without 1 and N |

The last box's interior graph was analyzed in the
[prior 2,3,4 threshold work](../monster_divisor_torsion_thresholds_20261129/README.md):
rank sizes 3,4,3; degree multiplicities 4,4,2 at degrees 2,3,4;
complement quotient K_(3,2), not a pentagon. Here we preserve all cover
adjacencies AND nonadjacencies before quotienting, and in one construction
preserve complement as an arithmetic reflection. An embedding uses a
subset of positive integer labels; it need not be the whole interval.
Use Q_N for the graph on 1,...,N with distinct vertices adjacent iff
their sum is a square; compare the prior
[Q25 path-cover surgery](../session257_permutohedron_squares_20261111/permutohedron/PROOF.md).

The 3-4-5 triangle is **not** a three-cycle in this graph: the only
three vertex labels with edge sums 9,16,25 are 0,9,16, up to order.
Instead a Pythagorean triple (a,b,c) produces a complementary pair of
edge sums (2a)^2,(2b)^2. Their sum is (2c)^2. Using multiple right
triangles with a common hypotenuse allows several directions at once.

## 2. Three literal axes, one of them 3-4-5

Write v=(i,j,k) in the exponent box [0,2] x [0,1] x [0,1], L=(2,1,1),
and epsilon(v)=(-1)^(i+j+k). Set c=425 and use the three pairs of legs

    (297,304), (255,340), (200,375).

Each satisfies a_h^2+b_h^2=c^2. The middle pair is precisely
85*(3,4). Gaussian multiplication supplies a recipe:
(3+4i)^2(15+8i)=-297+304i, and (4+i)^2=15+8i gives the third pair
after scaling by 25 and exchanging coordinates. The middle pair
reuses 3+4i directly at scale 85.

Put D_h=b_h^2-a_h^2, so D=(4207,50575,100625), and label each vertex by

    f(v)=c^2+epsilon(v) sum_h (2v_h-L_h) D_h.

For neighbours the signs are opposite, making the sum exactly one of
2c^2 +/- 2D_h, i.e. (2a_h)^2 or (2b_h)^2. The complement Cv=L-v
preserves parity and negates the centered displacement. Hence
f(Cv)=2c^2-f(v). In particular complement exchanges the two legs along
each axis, rather than merely permuting the vertex names.

For this explicit instance, positivity, distinctness and all 66
pair tests are in the replay. In lexicographic exponent order the labels
are

    21011,138989,239089,323411,331825,230675,
    130575,29425,37839,122161,222261,340239.

One can replace them by any common positive square multiple. This
gives infinitely many literal instances with precisely the same
cover graph and complementary arithmetic.

## 3. All finite Cartesian products of paths embed, with complement in even total rank

Let L be any positive integer side-length vector (vertex coordinates
0<=v_h<=L_h), with sum_h L_h even. Normalize the center to 1 and let

    D(t) = (t^4-6t^2+1)/(1+t^2)^2,
    f(v) = 1+epsilon(v) sum_h (2v_h-L_h)D(t_h).

The two rational functions (1-t^2)/(1+t^2) and 2t/(1+t^2) give a point
on the unit circle; D is the difference of their squares. Thus the
neighbour sums 2(1 +/- D(t_h)) are rational squares. For arbitrary
distinct vertices the candidate sum reads

    2(1+sum_h n_h D(t_h)),    n_h integer.

For opposite parities n=+/- (u-v); a nonedge is not a signed unit vector.
For equal parities n=+/- (u+v-L); the sum of the entries of n is even, so
again n is not a signed unit vector. If n=0 the sum is 2, already
nonsquare. The following elementary trick kills every other nonedge
using its own prime.

Choose a nonzero coordinate n_i=n. Freeze the other t_h at rational
values such that A=1+sum_(h!=i)n_h D(t_h) is neither n nor -n. This is
possible if any other coefficient is nonzero, since D is nonconstant;
if none are, A=1 and |n|>=2. As a function of t_i, the target sum is

    2 [(A+n)t_i^4 + (2A-6n)t_i^2 + (A+n)] / (1+t_i^2)^2.

The numerator, apart from a constant, is squarefree in characteristic
zero: the discriminant as a quadratic in t_i^2 is 32n(n-A) != 0 and
its constant and leading terms are nonzero. It has no root in common
with 1+t_i^2 since at t_i^2=-1 the bracket is 8n. After clearing
denominators, choose a prime divisor of a numerator value outside the
finite set of bad reduction primes and all previously used primes.
There are infinitely many available by Schur's elementary argument:
after an integer shift let the nonconstant polynomial have f(0)=a!=0;
if M contains every prime divisor of every nonzero value,
f(aMk)/a is 1 modulo each prime dividing M and eventually has
absolute value >1, a contradiction.

At the chosen prime there is consequently a simple numerator root
mod p and the denominator is a unit. Lift the root to a residue mod p^2
that is not a root mod p^2. This forces the target sum to have valuation
exactly 1. Record also the frozen coordinates modulo p^2, excluding their
denominator primes. By CRT the entire finite list of nonedge conditions
can be imposed simultaneously.

The CRT conditions are compatible with real positivity and injectivity.
The map D is locally open at t=sqrt(2)-1, where D=0 and D'!=0. Choose
small displacements so all labels are positive, avoiding the finitely
many collision hyperplanes. Those hyperplanes are proper: equality
as a formal linear expression would require u=v at equal parity, or
u+v=L at opposite parity, the latter impossible by the even total
rank. To meet the open conditions and all p^2 congruences, use a common
denominator q=1 mod their product, tending to infinity, and choose
numerators in the prescribed residue classes nearest the desired
real multiples of q. All nonedges have a nonsquare certificate
(odd valuation at their prime, or the constant 2). Multiplying all
labels by a common denominator **squared** gives positive integer
labels and preserves all square/nonsquare decisions, together with
complement as reflection across the scaled center.

An odd total rank grid embeds as an induced subgrid of an even one
by extending one side by one step. Thus every finite divisor-cover
box, and every induced subgraph of a box, embeds. The complement
assertion above is for even total rank. This is an effective
construction, not a good numerical size bound. In particular the
general construction need not use the 3-4-5 axis, unlike Section 2.

## 4. Where the small square-sum boards stop and what restores a path

The proper p^2qr cover needs a 4-cycle: pq, p, pr, pqr. Every pair in
Q25 and Q32 has at most one common neighbour, by direct enumeration,
so neither board contains that cycle. Exact end-of-interval minima
from the replay are:

| induced target | smallest N | labels, ordered as below |
|---|---:|---|
| ten proper vertices | 208 | 3,48,1,33,168,192,193,121,97,208 |
| entire twelve-vertex box | 897 | 1,97,24,3,337,481,624,192,360,744,40,897 |

The order is (pq,pr,p,pqr,p^2,qr,p^2q,p^2r,q,r,1,N).
These minima do not require any numerical symmetry. The exhaustive test
seeds pq,pr by two common neighbours (p,pqr); it tries their p^2 and qr
extensions, then intersects neighbourhoods for each of the four remaining
degree-two vertices. For the full box it tries the two missing corners
with their required three neighbours and forbids every extra chord.
q/r exchange and divisor complement allow the two seeded pairs
independently to be increasing, so those two symmetry cuts lose no
solutions. Monotonicity in the interval endpoint means checking 207 and
896 with no solutions certifies the respective lower bounds.

On the ten proper vertices rank parity gives a 6-to-4 split. There is no
spanning path even after choosing any valid square-sum labels for this
induced target: alternating can only tolerate imbalance at most one.
A full-box Hamilton cycle, written in divisor coordinates, is

    1, p, pq, pqr, N, p^2q, p^2, p^2r, pr, r, qr, q, 1.

Accordingly, either single corner suffices to restore a spanning path,
and both corners are needed to restore a spanning cycle using only
these vertices. This is a precise path-surgery distinction between the
small prime/prime-cube cases and the three-axis block; it is not a
claim about whole-board Hamiltonicity outside the selected vertices.

Replay: python3 replay.py (standard library only).
