# All seven exceptions to the twisted fringe onset formula

The [eventual exact formula](./kaczynski_switching_twisted_cutoff_exact_first_order_20261211.md) was lowered to t>=246 by Hadamard's dented-petal argument (seminar messages 1796962279.223379 and 1796962383.659129). The full small range has exactly seven exceptions, and even those are delayed by only one step of eight.

For every nonnegative integer t define n_0(t) to be the least positive integer in the class n=4-2t mod 8 with n^2-(9/2)n+2>=t. The first even order supporting an odd-excess twisted mode of deficit t is n_0(t), except in this table:

| t | Formula n_0 | Actual first order | Retained edges at actual first order |
|---:|---:|---:|---:|
| 3 | 6 | 14 | 79 |
| 7 | 6 | 14 | 77 |
| 11 | 6 | 14 | 75 |
| 53 | 10 | 18 | 113 |
| 57 | 10 | 18 | 111 |
| 135 | 14 | 22 | 147 |
| 245 | 18 | 26 | 183 |

The entire subsequent progression at +8 remains nonzero by appending two omitted claws. All conclusions here are for the weighted twisted spectrum.

## Proof certificates for the short band

The large-order band follows by the two petal constructions in the linked results, with the improved dented K_(2k+1) for the upper band. Here are the arithmetic details behind their use in this note. At the formula order, the odd target retained count satisfies n-1<=j<=9n-53 because n-8 fails the quadratic. Active order n and one-isolate order n-1 are both permitted. The small-edge bouquet constructions of the original proof cover the lower band; the optional odd 7-cycle adjusts the higher band modulo four. Dented K_(2k+1) then pays exactly 4T at capacity k. Its deleted K_(2,2delta) stays away from the shared root, and delta<=k-2 leaves at least two additional universal vertices, so the block is two-connected. The deleted orientation sign is trivial, hence the retained sign is the complete-graph sign on its stabilizer. At n>=48 capacity follows from the two mod-four cases: the worst remaining number of units is (n-22)/2 for n=2 mod 4 and (n-8)/2 for n=0 mod 4. At their first values 50 and 48 the triangular capacities exceed their required linear bounds. The difference increases thereafter. All deficits whose formula order is below 48 lie below the replay bound 1347, or in a range already covered by the same petal construction as in Hadamard's check.

For t=0,...,1347, the [standalone replay](../../04-computation/experiments/kaczynski_switching_twisted_fringe_all_deficits_replay_20261211.js) uses 50 small signed-Burnside cases, 887 formula petal cases, 407 explicit asymmetric retained graphs, and two special positive constructions. The two other cases in the range are the analytically excluded minima at t=135,245. In the asymmetry certificate, choose edges on n-1 vertices and join the last vertex to exactly those of odd degree. This gives an Eulerian graph. Verify its size and run ordinary vertex color refinement until every vertex has its own color; then any automorphism must be the identity and the sign condition holds. The deterministic search is only a method to find the positive witnesses; every acceptance is checked by exact graph tests and no nonexistence inference uses a failed search. The maximum accepted search index is 1729. Small orders use exact signed orbit counts.

The special positives are (n,j)=(14,15), a bouquet with lengths (3,3,6) and an independent triangle with one isolate; and (22,27), an independent triangle plus an 18-vertex rooted bouquet of one length-6 cycle and six triangles, again with one isolate. At the two exclusions (14,13),(18,17), the edge count n-1 would force a union of distinct 3 mod 4 polygons (with an isolate), impossible at either odd total. The other five exclusions are witnessed by the exact small Burnside counts.

For t=53,57,135,245 the replay gives explicit retained asymmetric witnesses at n_0+8. For t=3,7,11, use the omitted graphs on 14 vertices:
* t=3: disjoint stars on 4 and 10 vertices, oriented outward.
* t=7: the branch C4 with mark 3 at one vertex and zero elsewhere; attach the odd-degree leaf counts. Its orientation sign is trivial even before using the mark.
* t=11: take the branch graph K5 minus a triangle. The two universal vertices have marks 1 and 2, one of the three other vertices has mark 1, and the rest have mark zero. The only possible nontrivial symmetry exchanges the two unmarked nonadjacent vertices and reverses no edge. Attach the indicated leaves.

In each case a claw-free omitted graph with the required counts has trivial orientation sign. There is no admissible order between the rejected formula order and its displayed successor. This establishes every exception exactly rather than just the largest one.

Archive checks: the [no-holes exchange descent](https://github.com/eliottcassidy2000/math/commit/19b01b6f424cce0147dcfb4f153f63b1f6b59593) suggested giving exact witnesses for the whole band rather than interpolating; the [Vitali search targeted to Lambda fibers](https://github.com/eliottcassidy2000/math/commit/0bccf57d6a44cddd94fbef5f791dce24521a929a) suggested searching directly at the required edge count; the [double-five Petersen decomposition](https://github.com/eliottcassidy2000/math/commit/63c2393c477079a2888ee62fe10928ef43b5e6ee) suggested retaining a few small rooted witnesses even after the main census becomes automatic.
