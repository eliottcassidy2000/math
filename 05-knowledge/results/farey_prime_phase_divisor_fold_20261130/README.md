# A ramified Farey chart for the six core primes and four Monster extras

**Status:** elementary exact statements and finite checks. The
prime support observations are inherited; no new Monster subgroup/
element incidence or Chan–Pak claim.

## 1. Square sums give the fold, not the cover edges

Let C=(2,3,5,7,11,13), the first six primes and the prime support of
[Fi22](https://brauer.maths.qmul.ac.uk/Atlas/v3/group/Fi22), and let
E=(29,41,59,71), the support difference of the
[Monster](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/M/) and
[Baby Monster](https://brauer.maths.qmul.ac.uk/Atlas/v3/spor/B/).
The omitted five shared noncore primes are a separate shell. Use
the prior [prime support audit](../session32_square_monster_20261023/graph-audit/PRIME_SUPPORT_ADDENDUM.md);
here we restrict it to C and E rather than using all three shells.

The literal square-sum graph has exactly seven edges. Five are inside
the two parts, with sums displayed:

    2--7    (9),    3--13  (16),   5--11  (16),
    29--71 (100),   41--59 (100).

The two cross edges are 7--29 (36) and 5--59 (64). Thus the literal graph
is two four-vertex paths and an edge, and is NOT bipartite with C,E as
the two color classes. The useful distinction: the five within-part
edges are **fold partners**, not divisor cover edges. All five intended
pairs have p+q=2 mod 7. The raw phase zeta_7^(p-1) on C runs over all
six nontrivial seventh roots and exchanges paired phases by inversion:
multiplying the exponent by 3 runs through all six, its cube is -1,
and multiplier 2 only runs through three. This is the same 3-versus-2
distinction as the [ribbon aliquot clock](../zeckendorf_aliquot_permutohedron7_20261130/README.md),
but here it pairs static labels, not a temporal count.

On E the pairs are instead exact arithmetic reflections p -> 100-p.
The two outer primes have raw phase 1 and the inner two have nontrivial
inverse phases. In the combined alphabet 41 shares its phase with 13,
and 59 with 3. So a single mod-7 lookup or inversion action alone
cannot distinguish the two parts. The modulus 49 resolves all raw
prime labels among powers of 7.

## 2. One projective chart exposes both the six and the four

Use the Farey coordinate M(p)=(p-29)/(p-71), with primitive columns
and the point at infinity included. The matrix on [p:1] has determinant
-42, so it is not a unimodular Farey symmetry. This is the same
content-sensitive distinction as for the earlier
[determinant-seven tournament transfer](../chanpak_tournament_sl2_20261124/FAREY-SEVEN.md).
The four extra primes have coordinates

    29 -> 0,   41 -> -2/5,   59 -> -5/2,   71 -> infinity.

Reflection p -> 100-p is exactly M -> 1/M. For all eight remaining
finite points the denominator p-71 is a unit at 7, and

    M(p)=1+7 t(p),   t(p)=6/(p-71).

Thus the six core primes exhaust the six nonzero first blow-up
directions t mod 7, each once, and these can be recorded as nontrivial
seventh-root phases zeta_7^t as well. On the ten-point set the actual
projective reduction levels have these sizes:

| modulus on M | fibre sizes |
|---|---|
| 7 | 8,1,1 (the eight at 1, with 0 and infinity separate) |
| 49 | 2,2,1,1,1,1,1,1 |
| 343 | ten singleton fibres |

Explicitly v_7(M(p)-M(q))=1+v_7(p-q) for the eight points. The only
pairs with the second collision are (3,59) and (13,41), since their
differences are 56 and 28. Hence the unnormalized chart needs 343,
one level more than the original primes, whereas the normalized
directions need phases zeta_49^t to split those two pairs. Dividing by
7 after centering is essential.

The phase pairing t -> -t on core directions and the exterior
reflection are compatible only after reduction. There is no single
rational Möbius involution effecting both sets of named exchanges:
three specified values among the four extra sites already determine
p -> 100-p, which does not carry C to itself. In the blow-up chart
inversion acts by t -> -t/(1+7t), explaining the first-order sign.

## 3. Why 7 and 21 show up as different Farey obstructions

For any centered quartet b-a,b-d,b+d,b+a, a>d>0 positive integers,
the analogous matrix normalizes the inner points to -u/v and -v/u
where u/v=(a-d)/(a+d) is reduced. The Farey determinant of the outer
pair is 1; that of the inner pair is D=v^2-u^2. For odd D the
coprime factorization (v-u)(v+u)=D classifies the widths:

| inner determinant | reduced inner ratios (absolute) | outer width : inner width |
|---|---|---|
| 7 | 3/4 vs 4/3 | 7:1 |
| 21 | 10/11 vs 11/10; 2/5 vs 5/2 | 21:1; 7:3 |

The 7-packet is the two legs of the 3-4-5 triangle; it is precisely
the difference 4^2-3^2. The Monster quartet realizes the nontrivial
factorization 21=3*7: its widths are 21 and 9, so their reduced ratio is
7:3. Its inner projective points collide both mod 3 and mod 7, but not
mod 9 or 49. More generally the only centered width ratio with inner
determinant 7^k is 7^k:1, since the two factors are coprime.

Farey determinant is not graph distance (edges have absolute
determinant 1; see [Jones–Singerman–Wicks](https://www2.math.ethz.ch/EMIS/journals/SLC/opapers/s18jones.pdf)).
The 7-packet and the 10/11 determinant-21 packet have distance 2,
via 1/1 on the positive chart. The 2/5 determinant-21 packet has
distance **4** via 2/5,1/2,1/1,2/1,5/2. For the lower bound, neither
endpoint is adjacent to 1, infinity, zero or any negative fraction.
Its first neighbours must lie on its own positive side of 1.
There is no edge between finite positive fractions on opposite
sides of 1: for a/b<1<c/d its determinant bc-ad is
b(c-d)+d(b-a)>=2. Thus no path of at most three edges. Negating all
fractions preserves the graph. This is a literal difference between
the two determinant-21 types, not an explanation of the Chan–Pak
nonoccurrences.

## 4. The exact two-sheet divisor lift over the five phase pairs

Take the [prior square-sum divisor-cover grid](../square_sum_divisor_pythagorean_grids_20261130/README.md).
Its ten proper nontrivial sites have six odd-rank and four even-rank
vertices. Complement gives three pairs on the first shore and two
on the second. The cover quotient is K_(3,2). On the pairs let A be
[p] (both degree 3), B=[q], C'=[r] (degree 2); let X=[pq] (degree 4)
and Y=[p^2] (degree 3). The A--X join carries all four sheet-to-sheet
edges. Each of the other five joins is a perfect matching between its
two sheets.

There is exactly one invariant binary twist on the five matching
joins: their base graph is connected with one square B-X-C'-Y-B.
Transport around the square exchanges sheets. Indeed one lifted
route is q,pq,p^2q,p^2,p^2r, ending at the complement of q.
Conversely any five matching choices with odd twist give the same
divisor graph up to swapping individual sheet names: fix the matchings
along a spanning tree by sheet swaps, and the remaining edge is
determined by the twist. This classifies the lift, not just its
degree histogram.

Keep the five phase pairs on the primes fixed and require both literal
cross edges 7--29 and 5--59. There are exactly **32** such labelled
divisor cover graphs. The double join A--X can be chosen in six ways.
It covers one of the two observed bridges in two cases and neither in
four cases. The matching graph has five sign choices and one parity
equation, with an unfixed cycle sign even after imposing both bridges.
Thus the count is 2*2^3+4*2^2=32. Every such completion adds twelve
cross edges to the raw graph and removes the five within-part fold
bonds from the *edge relation* (retaining them as named involution
pairs); this sharp 17-edit distance is attained. It cannot be reduced
because the target needs fourteen cross edges and has no inside edges.

This isolates three different roles of the same numbers: a roots-of-unity
address on individual primes, a complement pairing, and an independently
constrained cross-edge relation. The six-way rotation is not a cover
automorphism; it would have to move degree-2 vertices to degree-3 ones.
And the phase data alone do not choose one of the 32 coherent lifts.

Replay: python3 replay.py (standard library). It checks the exact square
sums, reduction fibres, determinant types, and counts all 32 completions.
