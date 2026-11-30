# Two tournament gaps without a tournament census; the 3n+1 flag quotient

**Status:** structural gap proof and a marked flag identity. The known
gaps themselves are not new, and no all-odd realizability proof is claimed.

## 1. A four-site cut proof of the forbidden value 21

Use the [Grinberg–Stanley odd-cycle formula](https://arxiv.org/abs/2307.05569).
Write J=(H-1)/2. Up through order six, J is the number of directed
odd cycles (of length at least three, rotation unmarked) plus twice
the number of disjoint triangle pairs. The factors over ordered strong
components multiply. Thus 7 (prime), and then 21=3*7, can be excluded by
excluding the strong values 7 and 21. This replaces the small tournament
census in [the inherited proof](../../../01-canon/theorems/THM-1370-h-spectrum-omits-7-21-all-n.md)
with local identities; it is not a proof that never compares small counts.

* At strong orders three and four the counts are respectively 3 and 5.
  At strong order five, [Moon's Theorems 1–2](https://doi.org/10.4153/CMB-1966-038-7)
  give at least three triangles and a spanning odd cycle, so H>=9.
  [Busch](https://www.combinatorics.org/ojs/index.php/eljc/article/view/v13i1n3)
  gives H>=5^((s-1)/3) for strong order s, excluding 7 at six and larger
  orders and both gaps at seven and larger orders (where H>=25).
* At strong order five, if there is an extreme score, pass to the
  converse if necessary to get a vertex x of outdegree one with only
  out-neighbor y. Put B=T-{x,y}, O={z in B:y->z}, I=B\O. Triangles
  avoiding both x,y number at most one; triangles via y but not x are
  cut arcs O->I, numbering at most two. For each o in O there is one
  triangle x,y,o and at most one 5-cycle via x,y,o, since there is at
  most one two-arc path on the other three sites with prescribed start.
  Hence J<=1+2+2*3=9. Otherwise all outdegrees are two. This regular
  five-tournament is the cyclic tournament with differences 1,2 mod 5:
  given a vertex 0, order its two out-neighbors a->b and its two
  in-neighbors c->d; b must beat c,d; c already beats 0,d and so
  loses to a; d then must beat a. This determines the type. There
  are five triangles by source-counting transitive triples; a
  spanning cycle must use five differences all 1 or all 2 to have
  sum zero mod 5. Thus J=7, not 10.
* At strong order six, if no degree is 1 or 4 then the degrees are
  three 2s and three 3s. Counting transitive triples by their source
  gives eight directed triangles. Each vertex-deleted five-tournament
  has degrees between 1 and 3 and must be strong: a nonstrong
  five-tournament has an ordinal extreme singleton (there is room
  for at most one nonsingleton strong component). Each card supplies
  at least one 5-cycle, so J>=14.

It remains to handle strong six with x of outdegree one, after converse
if necessary. Use the same x,y,B,O,I, now with B of order four. For
o in B let L(o) count directed two-arc paths in B starting at o and
let b_o be 1 when B-o is a directed triangle, zero otherwise. Let
P(a,b) count Hamilton paths in B from a to b, and write

    t = number of triangles of B,
    w(o) = 1+L(o)+2b_o,
    W(a,b) = [a->b in B]+P(a,b).

Then the exact cut identity is

    J(T) = t + sum_(o in O) w(o) + sum_(a in O,b in I) W(a,b).       (*)

An odd cycle using x starts x->y->o, then either closes or traverses
two more B vertices before closing. A disjoint triangle pair must
use x,y,o on one side and B-o on the other. A cycle using y but not
x enters y from I and exits to O; the part in B is one arc for
triangles or a Hamilton word of B for 5-cycles. These cases prove (*).

There are only four structural *types of the contact board* B: an
order, a triangle with a sink, a triangle with a source, and the
strong four-tournament. If strong, take a directed four-cycle
and orient its two diagonals. Rotation acts transitively on the
four diagonal choices (it sends one diagonal to the other and
the other to the first reversed). The proof below uses cut
expressions, not a table of all six-tournaments.

1. **Ordered B.** Label the order 0,1,2,3. Then w=(4,2,1,1),
   W(i,j)=[i<j]+[(i,j)=(0,3)]. If 0 is absent, J<=4+3=7.
   If 0 is present and 1 absent, with c,d indicating choice of 2,3,
   J=8-d+c(1-d)<=9. If 0,1 are present, J=11-2d-cd,
   equal to 11,9, or 8.
2. **Triangle with sink.** All four w are 3. If k triangle sites
   are selected and the sink selection bit is b, put
   delta=[k=1 or k=2]. There is delta cycle cut and the doubled
   cut arithmetic to the sink gives J=1+3(k+b)+delta+2k(1-b).
   At b=0 this is 1,7,12,16 from k=0..3; at b=1 it is
   4,8,11,13. In neither case 10.
3. **Triangle with source.** The source w is 6, the other w are 2.
   For the source bit b the analogous formula is
   J=1+2k+6b+delta+2b(3-k). It is at most 7 if b=0 and at
   least 13 otherwise.
4. **Strong B.** Use 0<1<2<3 with 0->3 reversed. Directly from
   its arcs and its Hamilton words
   0123,1230,1302,2301,3012, one gets t=2, w=(4,5,4,3).
   For O a singleton, the four weighted row sums of W are
   (3,4,2,2), giving J=(9,11,8,7). For |O|>=3 the weights alone
   push J above 10. For |O|=2 the cut is positive by strength.
   The only two pairs of weight sum below 8 are {0,3},{2,3}
   (both have sum 7); their cut sums are 3 and 2 respectively.
   Thus J>=11 for every two-site O.

For strong T, O is nonempty; an empty O makes y a sink. This completes
the 21 exclusion with no enumeration of six-vertex tournaments.
The Python replay independently checks (*) on the 60 possible
four-site mask placements, and is not used in the proof.

## 2. The square-sum comparison is a difference of maps, not a shared spectrum

Write Q_n on 1,...,n, and use the previous
[square-sum port comparison](../../../session211/square-sum-port-bridge/PROOF.md).
At Q15 the leaves 8 and 9 and the degree-two vertices force the path

    8,1,15,10,6,3,13,12,4,5,11,14,2,7,9.

The two other vertices, 1 and 3, already have their two required
edges; hence no branching. The new leaves 16 and 17 append at 9
and 8 respectively, because 16+9=17+8=25 and each has only its
one neighbor upon arrival. Thus Q15,Q16,Q17 represent one
underlying path after trimming the forced tips. In the inherited
[Pythagorean reflection mechanism](../../../01-canon/theorems/THM-4510-sum-graphs-as-reflection-orbits-pythagorean-zigzags.md),
the square labels 9,16,25 arise from 3–4–5. In particular all three
small orders map to the same scalar p=1, not to the tournament gap
21 under H=2p+1.

At Q23 the two-port contact is {2,13}, using sums 25 and 36.
The three leaf-rooted branches have different other endpoints
2,9,22. At Q25 the contact is {11,24}, using sums 36 and 49,
and there are ten leaf-rooted branches, with distinct other
endpoints. Both fixed leaves are 18. These endpoint counts
are inherited (and replayed here). Exactly these two inputs
defeat a globally count-preserving recipe H=2p+1, which would
force 7 or 21. The structural proof above explains the target
failure without running a tournament census. Keeping named
ports distinguishes otherwise invisible states; positivity
of a two-path state does not imply a tournament has the
desired ordinary scalar.

## 3. What 3n+1 retains after forgetting order

Take the [permanent host](../tournament_count_permanent_eth_20261130/README.md)
at its top slot query. A saturated word on its 3n+1 sites is

    S, R,L, S, R,L, S, ... , R,L, S.

This count-free pattern identity is 3n+1 because each of n occupied
joins contributes a pair and a separator, with one initial separator.
It has a precise forgetful map: forget the order of the n matched
pairs and the order of the n+1 distinct separators. A point of the
quotient is exactly a perfect matching. On each fibre the two
reordering groups S_n and S_(n+1) act freely and transitively;
these actions reorder words and need not be vertex automorphisms
of the host tournament. Thus saturated existence is literally
matching existence, not the problem of counting all paths.

Choose reference orders on rows and on separator labels, and
grade each saturated word by the sum of the two inversion numbers.
If z is the grade variable, the polynomial of each fibre is

    [n]_z! [n+1]_z!,       [j]_z=1+z+...+z^(j-1).

Proof is by inserting the greatest entry: it supplies exactly the
j possible inversion increments 0 through j-1. The grade-one
specialization z=1 recovers the factor n!(n+1)!; collapsing the
two permutation torsors leaves one point per retained matching.
This is an explicit finite-set or Weyl-group shadow of the
[field-with-one-element viewpoint](https://www.ihes.fr/~soule/documents/f1-soule.pdf),
not a literal field or a proof of Chan–Pak. Here z is an inversion
weight, not the order of a finite field.

For a primitive d-th root zeta, d>=2, the fibre polynomial has
zero multiplicity floor(n/d)+floor((n+1)/d) (in particular exactly n
at -1), since exactly the
factors with d dividing j have a simple zero. So a root-of-unity
value can forget *all* the matching information; the first
nonzero normalized coefficient instead retains it. This is
why vanishing phase tests and existence cannot be identified
without tracking the normalization. With z=e^t, the single factor
has real-log expansion

    log([j]_(e^t)) = log j + (j-1)t/2 + (j^2-1)t^2/24 + O(t^4).

This follows by writing the factor as e^((j-1)t/2) times
sinh(jt/2)/sinh(t/2). The real variable uses e to interpolate;
the angular phase at a d-th root uses t=2*pi*i/d. They are
two readings of the same polynomial, not interchangeable
normalizations.

For odd positive n the accelerated Collatz operation makes an
additional quotient by 2^a, with a=v_2(3n+1). Its log increment is

    log 3 - a log 2 + log(1+1/(3n)).

The tripling and cap are literally the same size expression;
the valuation and division are not supplied by the permutation
torsor. Even n gives a valid top query but is not an odd
Collatz step. No assertion about Collatz convergence or
the full positive Chan–Pak spectrum follows.

Replay with python3 replay.py.
