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
