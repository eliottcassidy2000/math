# Round 3: What the modified metagraph forgets

**Proved:** the partner operation need not descend to unmarked tournaments
or even to their converse quotient; the correct quotient is a weighted
multigraph. Also proved: an exact parity-contracted SAT presentation of the
blue endpoints, on the **incomparability** graph, not the whole tournament
cube. The sizes below are finite exact. None of this claims a new absolute
Hamilton-path target.

## 1. The forgetful quotient is not a function

Write X(P) for the closure cube of a fixed directed tree frame with poset P,
and kappa for flipping all and only incomparable pairs in P. As in Round 2,
kappa defines an involution after quotienting by Aut(P). Let f map those
marked classes to their underlying unmarked tournament classes. Then even
the demand f(kappa x)=f(kappa y) whenever f(x)=f(y) fails **within one chart**.

Order the pair positions lexicographically, starting with bit 0 at {0,1};
a 0 bit on {a,b}, a<b means a→b. At n=4 lock 0→1←2→3. There are no extra
comparable pairs. The locked mask is 41, with stored bits 8. Boards 26 and
30 are both transitive. Kappa sends them to masks 12 and 8 respectively.
Mask 12 has five Hamilton paths and mask 8 has one. Thus treating the
unmarked transitive vertex as having *one destination* loses the distinction
between exiting its class and staying in it. Passing to converse does not
help, since converse preserves Hamilton count. The same failure can start
in a genuinely nontransitive class: at n=5 use 0→1←2→3←4. Masks 884 and 886
are isomorphic with five Hamilton paths; their partners 538 and 536 have
three and five, respectively. The replay checks class membership and all
these counts by distinct mechanisms.

This is not an error in the original blue-line description for the
Hamilton-path-rooted tiling model. The new partner changes a different
set of coordinates and uses a different tag. Indeed every partner-blue
line with distinct labeled endpoints becomes a **transitive loop** in
the unmarked tournament quotient. Original axis-blue tracks a
reflection-fixed presentation, not the two-realizer property.

## 2. An exact replacement for the lost function

For concrete T, define C(T,U) to count bijections of P's vertices onto T's
vertices taking each comparable arrow to a matching tournament arrow, for
which flipping precisely the image of the incomparable pairs produces
a tournament of class U. Ordinary labeled fiber counting gives
~~~
W(T,U) = C(T,U)/|Aut(T)| = C(U,T)/|Aut(U)| = W(U,T).
~~~
In fact each resulting labeled board x in class T corresponds to exactly
|Aut(T)| such bijections; the board-to-board partner is an involution.
Hence the numbers W count directed incidences of a weighted unmarked
multigraph, including fixed incidences, rather than asserting a
deterministic map. A labeled two-cycle contained in one class contributes
two incidences to its diagonal. A labeled fixed board contributes one.
For a converse-folded multigraph sum W over both classes when distinct;
the same symmetry survives. Dividing each count by |Aut(P)| gives
groupoid weights, not plain counts of marked orbits. To count marked
orbits use the signed Burnside construction from Round 2.

The off-diagonal and diagonal separation has an exact test before counting:
if x and kappa x have different Hamilton counts, they are distinct even
in the converse fold; equality does not certify either collapse. A worked
finite census from the replay:
  
| Alternating path size | Marked boards | Ordinary classes | Converse classes | Fixed incidences counted on marked boards: marked / ordinary / converse |
|---:|---:|---:|---:|---:|
| 4 | 8 | 4 | 3 | 0 / 2 / 2 |
| 5 | 32 | 11 | 9 | 8 / 8 / 8 |
| 6 | 1024 | 56 | 34 | 0 / 4 / 12 |
| 7 | 16384 | 455 | 271 | 256 / 308 / 312 |

For example at size seven, 52 marked endpoints acquire a loop only upon
forgetting the mark, and four more only after converse is merged. At
size six the alternating chart covers every class; at seven it misses
one, so do not extrapolate universal coverage from six. A uniform source
star has no additional collapse from forgetting its mark (fixed split),
with counts in the replay. Merging under converse can nonetheless
produce **multivalent outputs** in a source-star chart: its partner is
converse on the whole payload, not on the apex. A converse class consisting
of one source-star class and a sink-star class has no ambiguity if the
latter is excluded from the chart. If both converse classes have a source, both have a sink as well;
then the two source-star types can give different quotient outputs. In the replay this starts at n=6. Do not conflate
a newly acquired loop with multivalence.

## 3. Remove redundant Boolean variables before running 3-SAT

Let G be the undirected graph of incomparable pairs of P. A **transitive
orientation** Q of G means whenever u→v→w in Q, uw is an edge of G and
u→w also belongs to Q. The blue endpoints in X(P), allowing fixed identity
endpoints for this count, are precisely the transitive orientations of G.
Equivalently Q is a conjugate order to P.

To see this, a directed Q path u→v→w whose endpoints
are comparable in P gives a directed triangle in one of P+Q or P+Q^op,
and if the endpoints are incomparable, transitivity of the completion
requires the closing Q arrow. Conversely suppose Q is transitive.
Any directed triangle in either union would contain two arrows of the
same order consecutively around the cycle (pigeonhole); transitivity
in that order then contradicts the third arrow. A tournament with no
directed triangle is a total order. The blue pair is its pair of orders,
rather than a color assigned to one arbitrary member of the unmarked
isomorphism class.

This characterization gives an exact compression algorithm:

1. Assign one reference bit to each edge of G. On every induced open
   wedge u–v–w, transitivity forbids both u→v→w and its reverse.
   This forces **one signed equality** of the two bits: they must
   point both into v or both out of v. Build the equivalence system
   with parity union-find. An inconsistent parity loop rejects.
2. In each triangle of G use cyclic reference directions. Its three
   literals must not all be equal. These are exactly the two ordinary
   3-CNF clauses for NAE. Substitute parity representatives and simplify.
   Wedges and triangles exhaust the length-two tests in the definition.
3. If c signed components survive Step 1 and r have an occurrence in
   the remaining clauses, each solution of the r-variable instance
   expands in exactly 2^(c−r) ways to a labeled blue endpoint. This is
   an exact count identity, not a #SAT claim.

The reduction uses at most O(n³) local triples and never needs Hamilton
path probes. For example an antichain has no wedge equalities, so
clause compression is not automatic. If G has no triangle, parity
alone solves the problem. More explicitly, each non-isolated connected
component is forced to orient all edges from one side of a bipartition
to the other; a nonbipartite component is impossible. This gives exactly
2^b blue endpoints when G is bipartite with b non-isolated components
(and zero when it is not).
The case b=0 is the identity partner, not a distinct pair. This view
explains why a width-two connected incomparability core has two blue
endpoints even when the extension set between them is enormous.

For comparison, [Big O Speedrun's 3-SAT board](https://bigospeedrun.com/3sat)
is bit-complexity decision, with per-input bounded error allowed, and
its size variable counts Boolean variables. This reduction ties that
variable to actual unresolved parity components, not to the number of
tournament vertices; counting solutions is a separate goal. The
[APSP board](https://bigospeedrun.com/apsp) requests all distances for
general directed polynomial-integer weighted inputs in a word-RAM model.
The Round 1 ideal DAG instead has one source, a topological ordering by
rank, and (possibly signed) local defect increments; its *minimum*
can be evaluated by one topological relaxation, but its *whole
polynomial* needs coefficient propagation. Fast APSP is not a replacement
for exact coefficient propagation or for finding a finite inverse
across all tournament sizes.

Replay: [round3.js](round3.js), [receipt](round3-receipt.txt).
