# Tournament dictionary II: a cut obstruction and a minimal repair at order five

**PROVED** (cut obstruction, minimum packet size, Walsh diagonalization);
**FINITE-EXACT** (order-five eigenvalue signatures). This continues the
[matching-flip dictionary](riemann_tournament_dictionary_matching_flip_petersen_20261211.md).
The operators count flip packets, with weights on the ordinary quotient; they
do not impose that the packet itself is directed in the source tournament.

Let `K(F)` translate the labelled orientation cube by the edge set F.
On the Walsh support X its eigenvalue is `(-1)^|F∩X|`. A packet family
invariant under relabelling gives a sum of these translations acting on
the class-function space. As before, precisely the automorphism-even
support orbits give invariant Walsh lines.

## What all even-degree packets forget

For a vertex subset S, let δS be its cut. If F has even degrees, then
`|F∩δS| = sum_(v∈S) deg_F(v) (mod 2) = 0`. Therefore **every**
even-degree packet family is blind to replacing X by X xor δS, and is
blind to conjugate supports after passage to the unlabelled quotient.
Conversely the labelled family of individual triangle translations detects
each non-cut difference: if Y meets all triangles evenly, define
`b_v=1_Y(0v)`, with `b_0=0); the triangle with 0 gives
`1_Y(uv)=b_u+b_v` and hence Y is a cut. This converse uses individually
labelled triangles, not one operator that sums them.

The two four-edge survivors at order five in the matching dictionary
are an exact obstruction, not a finite search miss:
`X={01,03,04,12}` is a tree and
`Y={03,04,13,14}=X xor δ{1}` is a four-cycle plus isolate.
Both are automorphism-even (the tree's only nontrivial automorphism
swaps the two leaves at 0, keeping an outward rooted orientation;
cycle reflections reverse four edges). They have identical A and D₂
eigenvalues and there is no larger matching to test. Adding *all*
Eulerian packet operators cannot remove this collision. In particular
adding triangles separates the six-edge collision but not this one.
This is a cut/cycle duality obstruction, not a Ramsey or counting
obstruction. An orientation-dependent circuit operator (only reversing
cycles actually directed in the source) is not a packet translation and
is not included in the impossibility statement.

## A path packet suffices, and size three is minimal

Let P sum the 60 unoriented paths of length three in K5 as flip packets.
The four exceptional supports (all other pairs are already separated
by A and D₂) have eigenvalues:

| support, pairs from its smaller-labelled endpoint | A | D₂ | triangle packet | P |
|---|---:|---:|---:|---:|
| 01 03 04 12 | 2 | -1 | 2 | -4 |
| 02 03 12 13 | 2 | -1 | 2 | -20 |
| 02 03 04 12 13 14 | -2 | 3 | 10 | -12 |
| 01 03 04 12 14 23 | -2 | 3 | 2 | 4 |

Thus (A,D₂,P) has 12 distinct joint signatures, accounting for all 12
class-function lines of A000568(5). Any relabelling-invariant packet
operator of size at most two is a linear combination of identity, single
flips, matching pairs and incident pairs. If B sums the incident pairs,
`A²=10 I+2D₂+2B`; none of these can split either collision.
Size three is therefore optimal for a state-independent uniform packet
family on this quotient. By finite interpolation on the 12 distinct
triples, every operator diagonal in the invariant Walsh basis at order
five is a polynomial in (A,D₂,P). This does not assert that the three
operators reconstruct individual tournament classes or that such a
fixed-size repair exists at every order.

The path packet is the smallest connected packet with four vertices
and two odd-degree ports. Its pairing with a cut is exactly the XOR of
the two endpoint bits; the two intermediate vertices cancel. In the
[runner clock](riemann_tournament_dictionary_matching_flip_petersen_20261211.md),
a simultaneous wall is a union of residue-class cliques, so P is
**not** a physical one-wall operator. It can only represent a compound
sequence, where order, observer and marking have to be checked. Next
test: search for the least chronological separation for such a
three-edge path packet in a fixed runner clock, rather than count it
as an instantaneous move.

## Exact replay of the extra columns

    from itertools import combinations, permutations
    E = list(combinations(range(5), 2))
    def mask(edges):
        return sum(1 << E.index(tuple(sorted(e))) for e in edges)
    paths = {mask(zip(s,s[1:])) for s in permutations(range(5),4)}
    tris = {mask(combinations(s,2)) for s in combinations(range(5),3)}
    def eigen(family,x):
        return sum((-1)**((x&f).bit_count()%2) for f in family)
    assert (len(paths),len(tris)) == (60,10)
    assert [(eigen(tris,x),eigen(paths,x)) for x in (29,54,126,221)] == [
        (2,-4),(2,-20),(10,-12),(2,4)]


## The first separating circuit for a family of all-level matching aliases

Take even r≥4, n=2r−1, and the two support graphs X=P_(2r−1) and
Y=C_r disjoint union P_(r−1), where the subscript is the vertex count.
They have the same spectrum at **every** matching level, but the sum of
all simple r-cycle translations has Y eigenvalue minus X eigenvalue
exactly 2^r. Every shorter simple-cycle sum (length at least 3) gives
equal eigenvalues. For r=4 the first circuit eigenvalues are -7 and 9,
on seven vertices. The order-five cut example above explains why a
circuit repair cannot work for all pairs.

Here is a seam calculation proving both claims. Mark each selected support
edge by x and each run of selected consecutive edges by y. In a cyclic
word only, assign the all-selected word zero runs; it will represent a
whole cycle rather than a forest. With previous state 0 or 1, set

    M = [[1,xy],[1,x]],     e = [1,0],    u = [1,1]^t.

The polynomial for a path with h edges is e M^h u, and that of a cycle
with r edges is tr(M^r). Cayley–Hamilton applied to M^r yields

    tr(M^r) e M^(r−2) u − e M^(2r−2) u
        = det(M)^r e M^(−2) u
        = x^r (1−y)^(r−1).

The last identity follows from det M=x(1−y) and
e adj(M)^2 u=x²(1−y); the equality is polynomial after clearing
denominators. This is the trace-versus-endpoint distinction of
[the strip boundary calculation](https://github.com/eliottcassidy2000/math/commit/7b66aa3794d3a5fc98a0611716cd3b349ed7d4f6)
in a different, two-state setting; no p-adic kernel identification is used.
The difference counts no forests below m=r selected edges. Extracting
the coefficient of x^m y^m counts matchings *in the support*, so all
matching numbers agree, even at m=r. Consequently the matching-flip
spectra agree as well: expand (-1)^|F∩X| as a sum of (-2)^|H| over
H⊆F∩X; the number of matchings F containing a fixed matching H depends
only on |H|. Both support types are automorphism-even, since path and
cycle reflections reverse even edge counts in coherent orientations.

For a fixed simple ℓ-cycle packet F use the same expansion and sum
over F. A forest H of m edges and a nonempty path components can be
completed to an ℓ-cycle in a number depending only on (m,a).
Indeed contract each of the a paths to an oriented block, add
ℓ−m−a singleton vertices from outside H, and count cyclic orders, up
to common reversal. The cases with zero available completions and
the empty H are also determined by (m,a). Thus the matching counts
are not the only data that agree: *all* completing forest terms with
m<r cancel between X and Y. At ℓ=r the full C_r is contained once in
Y and not at all in X; the difference is (-2)^r=2^r. At ℓ<r neither
support can contribute a whole cycle. The use of the seam identity
keeps the order at which a cycle sensor first distinguishes the two,
rather than just producing some nonzero weighted signature.
