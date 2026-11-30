# PRIMEGAME's six-control/four-counter split and a minimal tournament lift

**Status:** proofs plus a literal integer replay. The one-hot register
interpretation and prime-output theorem are inherited. The lift minima
and two-sheet arithmetic below do not assert that undecorated tournaments
are universal machines.

## 1. First ten primes, but not the first six versus the rest

Use [Conway's 1987 PRIMEGAME](https://gwern.net/doc/cs/computable/1987-conway.pdf),
with ordered fractions

    17/91, 78/85, 19/51, 23/38, 29/33, 77/29, 95/23,
    77/19, 1/17, 11/13, 13/11, 15/2, 1/7, 55/1.

The support is exactly the first ten primes. The inherited
[register decomposition](../primegame_blocks_register_decomposition_metagraphs_20261031.md)
and [machine dictionary](../machines_automata_fractran_tournaments_dictionary_20261101/README.md)
identify the **four counters** (2,3,5,7) and **six control tags**
(11,13,17,19,23,29). A configuration is

    2^a 3^b 5^c 7^d times (1 or one control prime).

The unmarked state 1 is not one of the ten prime sites. Marker rules
have at most one source and one target marker. Every marked state has
an unconditional fallback among instructions 1–11, so the final seed
rule 55 cannot create a second marker. This is a typed bipartition of
the prime alphabet, not a graph bipartition of the control transitions.
It differs from the [previous prime fold](../farey_prime_phase_divisor_fold_20261130/README.md)
even before replacing the Monster extras: 11 and 13 move to the
control shore; 2,3,5,7 form the counter shore.

For completeness this role split is determined by the orbit from 2:
the markers are the *only* primes among the ten with bounded valuations.
Here is the short phase argument (the corresponding outputs and exact
step counts are already in THM-4852/4853). After the unmarked candidate
N-1, the setup drains remaining 7 tokens after turning each 2 into one
3 and one 5, adds one 5, and fills a 7 pool from the 3s. At the first
trial for N the tag is 13 and the vector is (0,0,N,N-1).
At the beginning of a general trial it is (0,0,N,j) for 1<=j<=N-1.
Tag 13 for each token of its 7 pool enters 17, which consumes one 5 and
produces one 2 and one 3 if possible. After each completed block of j
successful steps, tag 11 refills the 7 pool from those 3s. Write
N=qj+r. After q full blocks and r extra successful subtractions, the
2 counter is N, the 5 counter is zero, and the 3 counter is r. The
next entry to tag 17 consumes one more 7. If r=0 the machine removes
17 and leaves 2^N 7^(j-1). If r>0 it consumes a 3, enters tag 19,
restores all N copies of 5 via tag 23, and returns via 11 with the 7
pool j-1 (one token from the 19 exit and r-1 from the residual 3s).
Thus each N is tested down to its largest proper divisor j, and its
unmarked checkpoint is a pure power of 2 precisely when N is prime.
The 2 valuation is N at those checkpoints whether or not N is prime;
the 3 and 5 valuations are unbounded during the following setup and
the 7 valuation is N-1 at the first trial. No orbit-periodic
interpretation of the counter shore is implied.

## 2. Ratios really do give arcs, but translation and priority are extra

For prime vertices u and v, the labelled arrow u -> v has ratio v/u.
It consumes one u token and produces one v token, so reversing the
arrow reciprocates the ratio. More generally a reduced a/b is the
ordered pair of integers b -> a and acts as a partial translation of
prime-exponent vectors, with domain n divisible by b. Many entries
split or fuse tokens; one arc between prime vertices cannot do that.
Indeed every pure prime-to-prime transfer preserves the total exponent
sum. A program made only of such arcs, on any finite prime alphabet,
has a finite reachable state space from any finite input and cannot
output the unbounded pure powers of 2 of PRIMEGAME.

On the six *marked* states strip off the counter change. The graph has
four reciprocal pairs, already visible in the undirected flag sketch
in the earlier register paper:

    29--11--13--17     and     19--23,

plus the one-way marked arcs 17 -> 19 and 19 -> 11. The transitions
from and to the unmarked state are recorded outside this graph.
A reciprocal pair of **projected** arrows need not be a pair of inverse
fractions, because a marked step q -> r has ratio (r/q) times its
counter multiplier:

| reciprocal seam | two-step marked return: counter multiplier |
|---|---:|
| 11,13 | 1 |
| 11,29 | 7/3 |
| 19,23 | 5/2 |
| 13,17 | 6/35 |

These are commuting valuation displacements when viewed without the
control tag. The three nonzero displacements generate a rank-two
triangle: in signed transfer coordinates they are (1,0),(0,1),(-1,-1).
They preserve both paired inventories a+c and b+d during each of these
partial two-step maps. The third is the simultaneous reverse of the
first two, not one prime-to-prime arc. The raw product
(5/2)(7/3)(6/35)=1 does not concatenate a legal run: the loops
are based at different tags and still have domain and priority
conditions. The only literal inverse fraction pair here is 11/13
with 13/11. Raising 11/13 above 17/91 makes the selector bounce between
11 and 13 once setup has drained the 3s, though every instruction
and every unordered pair still exists. This is precisely the type of
information loss separated in the [Fano return packet](../metagraph_primegame_20261102/PRIMEGAME_FANO.md)
and the [original four-vertex switch](../chanpak_farey_complementary_exact_20261122/FOUR-PRIMEGAME.md).

For any pair-ratio assignment from vertex values alone, the product
around a closed walk telescopes to 1. The marked two-step returns
above exhibit why a faithful compiler needs independent counter
weights, not just vertex ratios.

## 3. Minimal lifts into honest orientations

Let D be any finite loopless directed graph where both arrows may
occur on a pair. An oriented lift replaces each vertex by a nonempty
set of copies (its fibre). Required transitions are marked edges
between fibres. Other unordered pairs can be completed arbitrarily to
a tournament and are ignored by the scheduler. The following two
notions have different exact minima.

**One witness per arrow.** Write R for the undirected graph formed
by the reciprocal pairs. The minimum number of sites is
|V(D)| + tau(R), where tau is the vertex-cover number. Necessity:
each reciprocal pair requires at least one fibre of size >=2, since
two singletons allow just one orientation. Sufficiency: give two
copies to each vertex of a minimum vertex cover and one to the rest.
For each reciprocal pair use two different physical pairs to realize
the two arrows; requirements on different base pairs do not contend
for a physical pair. For PRIMEGAME, R is P4 plus P2, so tau=3
and the minimum is **9**. This is not necessarily an executable lift:
an arrival at the wrong copy may have no legal outgoing witness.

**Persistent, from any current copy.** Require for every arrow u -> v
and every copy of u an outgoing marked edge to some copy of v.
The minimum is |V(D)| plus the number of vertices incident to R.
Indeed if v is a singleton and the pair is reciprocal, the requirement
for u -> v forces every u-copy to point to v, leaving no outgoing
arrow for v -> u. Thus both fibres must be double or larger.
Give two copies to precisely the incident vertices. For a reciprocal
pair u<v orient its four cross edges as

    u_0 -> v_0 -> u_1 -> v_1 -> u_0.

For one-way base pairs orient all pairs the allowed way and mark a
deterministic target copy for each source copy. This attains the bound,
and the two directions are each supported exactly once per source on
reciprocal pairs. For the six tags of PRIMEGAME every tag is incident
to R, giving **12** as the minimum for this persistent specification.
The arithmetic and first-enabled order remain side data; the unmarked
setup/exit is an external port, not counted among the 12 core sites.
The result is not a lower bound for arbitrary TM encodings with
counter-dependent reuse or different semantics.

At the minimum lift every reciprocal seam forces a directed 4-cycle,
since on a 2-by-2 cross graph each vertex must have an outgoing edge.
It follows that the two-step projected return exchanges the two copies,
in the same sense as the sheet swap in the previous divisor cover.
With either choice of the two within-fibre diagonals, the resulting
four-vertex tournament has exactly two cyclic triangles: each diagonal
closes one of its two directed length-two routes. They intersect,
so its Hamilton path count is exactly 5 by the odd-cycle formula
of [Grinberg–Stanley](https://arxiv.org/abs/2307.05569).
This gives four actual 5-count subtournaments of the persistent lift,
one on each seam. They can overlap; no sum or product of those four
counts is asserted for the full 12-site tournament.

## Replay

Run python3 replay.py. It factors Conway's entries, checks the four
reciprocal seams, the arithmetic return triangle, the 12-site marked
orientation and the size-three vertex cover, and independently runs
literal integer PRIMEGAME through candidate 60.
