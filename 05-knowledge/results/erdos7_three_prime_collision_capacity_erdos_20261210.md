# Erdős #7: sharp six-cell collision capacity for three prime coordinates

**Status:** PROVED local certificate; unrestricted [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7)
is OPEN. This extends the [two-coordinate collision test](https://github.com/eliottcassidy2000/math/commit/4738aa6555c15cbf24b7803a51b7839f2454ac35).
The ambient context is a 3-free odd fiber, with a single repeated modulus
A=pqr for three distinct primes p,q,r≥5. Freeze a chart modulo A.

## Projection and unpaid cells

Restricting a rule with modulus m to a chart n=b+At either kills it or
gives one rule of modulus d=m/gcd(m,A). It is live on the subcube
marking the coordinates dividing gcd(m,A). At each d>1 and each support
S⊆{p,q,r}, there is at most one original rule: its modulus is d·∏(s in S)s.
Any overlap of two live rules at the same d is a genuine collision if
their projected residues differ. This inequality is independent of b
where the rules meet: their two original congruences and the chart are
jointly compatible exactly when they are pairwise compatible, by CRT.
Same projected residues can be deduplicated.

Pay first for every cube where a projected modulus 1 is live, and every
proper subcube where different projected residues at a common modulus
collide. Call the remaining cells H. If the original system covers, each
cell of H has a genuine remaining collision, since otherwise its local
cover has distinct moduli all coprime to 6, impossible by
[Hough–Nielsen](https://arxiv.org/abs/1703.02133).

**Claim.** A fixed projected modulus d>1 can sponsor at most six cells of H.
Consequently a cover needs at least ceil(|H|/6) distinct point sponsors.
Six is attainable as a local capacity, not as a global cover.

## Proof

A pair sponsoring an unpaid cell must together specify all three
coordinates. If an empty-support rule at d is present, all proper-support
rules active in an unpaid cell must agree with it. Then only the unique
full-support rule can sponsor, at its single point.

Otherwise count the pairs not using the full-support rule. Three types
of pairs comprise one single-coordinate rule and the complementary
two-coordinate rule; they give at most three points altogether. The
other candidates are the three pairs among the two-coordinate rules
xy, xz, yz. If only two of those pairs meet, they give at most two
points. If all three pairs meet, the three rules agree on every shared
coordinate, so all three intersections are the same point. Thus these
pairs always give at most two distinct points. Pairs using the unique
full-support rule add at most one. The total is at most 3+2+1. ∎

**Sharp certificate.** Use one projected prime d≥5, coprime to 6A.
Take the three single-coordinate rules x=0, y=0, z=0 with common
d-label 0. Use xy=(1,1) with label 1, xz=(1,1) and yz=(1,2) with
label 2, and xyz=(0,0,0) with label 1. Each is an ordinary CRT rule
at its stated support, with distinct original moduli. No proper
subcube is paid by these rules: the planes have common label, and
a two-coordinate rule is disjoint from both of its constituent planes.
Exactly six points pay: (1,1,0), (1,0,1), (0,1,2), (1,1,1),
(1,1,2), and (0,0,0). An upper-dimensional repeat at A can be placed
on other cells without spoiling this local sharpness.

**Next obstruction.** Count the geometry of the unpaid cells rather than
only their cardinality. Three-coordinate sponsors have a restricted
decomposition into three complementary-support intersections, a two-point
configuration from the face pairs, and one independently located point.
For four or more coordinates the projection becomes a finite labeled
subcube packing problem; identify the sharp sponsor capacity and the
minimum number of sponsors on a given unpaid set.
