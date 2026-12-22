# Even-run barrier and the first correction at every fixed torsion quotient

[Erdős's fixed-quotient concentration](https://github.com/eliottcassidy2000/math/blob/130945613f42840b4ea8b7b9b5347ef5e2c337a2/research/erdos-gilbreath-fixed-quotient-shortest-word-torsion-concentration.md) gives C(G)=C(Q)(h!)^q/h·(1+O_q(1/h)), with H=G[2], h=|H|, Q=G/H, q=|Q|. The first correction can in fact be isolated in every fixed Q, even for exponent eight and above.

**Even-run lemma.** Every monochromatic shore run in a legal shortest Hamilton listing has even length. Initially every shore has even unused size h. At a departure which would create the first odd partial shore, there is exactly one shore with odd unused cardinality. The doubled hop t between different shores is nonzero: the map 2:Q→2G is injective. If t∈H, invariance forces that partial set to be a union of two-element orbits, contradicting odd size. If t∉H, invariance transports the entire partial set to a distinct shore of the same odd cardinality, which does not exist. Thus odd partial size never appears at a run boundary. The final full run also consumes an even number. This is an invariant on actual visited sets, not a parity approximation to the word.

**Theorem.** For a shortest Hamilton listing of Q, count the adjacent differences lying in Q[2] (nonzero automatically). Let a(Q) be the mean over all C(Q) such anchored listings. Then as h grows at fixed Q,
```
C(G) = C(Q)(h!)^q/h · [1 + 2 a(Q)/(h−1) + O_q(h^(−2))].
```
For trivial Q use a(Q)=0. If Q is elementary abelian, a(Q)=q−1, recovering the exponent-four first correction. If Q is nontrivial cyclic, a(Q)=q/2, because the unique involution is used exactly within the forced consecutive pairs and never across them. Hence for G=C8×C2^m the coefficient is 4 rather than the exponent-four group with the same quotient size, where it is 6.

## Multiple splits are second order

Use the previously proved named-shore schedule bound: a run consuming u among v unvisited vertices and leaving w=v−u pays at most sqrt(binom(v,w)) choices instead of binom(v,w) at each departure. The bound applies whether t preserves a shore internally or transports the partial set to another already specified shore. All run lengths are now even. Let m=h/2, define W_a=sqrt((2a)!), and C0=q(q+1) (the schedule-count exponential factor from the cited concentration proof). The weighted ordered composition total satisfies
```
B_m = 1+C0 sum_(a=1)^(m−1) binom(2m,2a)^(−1/2) B_(m−a).
```
Because binom(2m,2a)≥binom(m,a)^2, the total coefficient sum is O(1/m), and the same induction as before bounds B_m and yields B_m−1=O_q(1/m). The contribution with two or more extra runs on one shore is
```
C0 sum_(a=1)^(m−1) binom(2m,2a)^(−1/2)(B_(m−a)−1)
= O_q(m^(−2)).
```
Indeed a=1 gives O(m^(−2)), a=m−1 vanishes, and the sum over 2≤a≤m−2 is O(m^(−2)) since the reciprocal binomial sum is O(m^(−2)) there. For different split shores, the two O_q(m^(−1)) factors multiply. Hence the whole two-or-more-extra schedule weight is O_q(h^(−2)) relative to the unsplit count. This eliminates the apparent possibility of a first-order multi-return contribution at higher exponent.

## One split and the marked quotient edges

There is exactly one partial shore R from its departure to its return. During this interval every doubled hop must fix R setwise as a shore, so belongs to H, and the partial visited subset in R must be invariant under all the hops. These are precisely the doubled differences of steps within the corresponding Q[2]-coset. Let L≤H be the subgroup they generate, d=|L|. The partial set is a union of L-cosets. For given shore schedule and first-run size du, the relative number of realizations, normalized by (h!)^q/h for each anchored schedule, is
```
binom(h/d,u)/binom(h,du).
```
Any other quotient constraints can only reduce it. When the interval contains at least two distinct intervening shores, the doubled hops span at least two independent nonzero elements: if rank one, the successive quotients would alternate between exactly two shores, by injectivity of 2:Q→2G. Thus d≥4 and summing the displayed ratios gives O_q(h^(−3)), using binom(h,du)≥binom(h/d,u)^d and the endpoint bound on reciprocal powers. There are finitely many one-extra schedules at fixed q.

It remains to count R,S,R interruptions. Deleting the repeated R yields an anchored shortest quotient listing. At its R→S step, S−R∈Q[2], so the doubled quotient hop is zero; at the next step the new source S instead of R makes no difference to the doubled quotient shift. All other steps are unchanged, including their visited quotient sets. Conversely insert such an interruption at any marked adjacent involutory step of a legal quotient listing. Before the repeated R is complete, the sole extra constraint is invariance of its partial set under the single nonzero involution 2(S−R)∈H. The count is exact: sum over first partial sizes 2u, obtaining
```
sum_(u=1)^(h/2−1) binom(h/2,u)/binom(h,2u)
= 2/(h−1)+O(h^(−2)).
```
Both extreme u contribute 1/(h−1) for h≥6 and the rest are O(h^(−2)) via the reciprocal binomial bound. The anchored normalization is justified by translation symmetry: work with free starting point, then divide by N=hq, while the anchored quotient count divides by q.

Summing over all marked involutory edges proves the theorem.

Exact small quotient DP (same prefix mask/last vertex states as Lagrange, with an extra running sum of counts of doubled-zero transitions):
| Q | C(Q) | total marked edges |
|---|---:|---:|
| C4 | 2 | 4 |
| C2² | 6 | 18 |
| C8 | 16 | 64 |
| C4×C2 | 208 | 1168 |
| C2³ | 5040 | 35280 |
| C16 | 2048 | 16384 |
| C8×C2 | 374784 | 4159488 |
| C4² | 1259520 | 14039040 |

## Three archive bridges

* [October guarded even-response composition](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/clock_even_guarded_composition_20261026/THEORY.md) distinguishes automorphism-sign parity from degree parity and guards future operations by the same hidden state. Here actual shore-cardinality parity is inductively guarded by the common moving translation.
* [Noncommuting seam subgroup dictionary](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/05-knowledge/results/kaczynski_transport_seam_subgroup_dictionary_20261211.md) observes that the subgroup generated by adjacent marked quotients equals that generated by all support differences. The intervening hops likewise span a physical invariance subgroup; rank one permits exactly two shores.
* [Three-chart circular transport gluing onset](https://github.com/eliottcassidy2000/math/blob/3ff74665f867f0fcfc0a8a69745b7aa9f4796fd1/research/project-zeros-circle-transport-minimal-chart-obstruction.md) separates pairwise matching from a simultaneous common coupling. Here a partial shore must survive all doubled-hop transports simultaneously; permitting separate choices would miscount the longer one-return stratum.

All claims concern the abstract signed walk, not a physical prime tape.

## All-orders compiler for fixed Q, including exponent eight and above

The even-run lemma also extends the finite short-run coefficient recipe beyond exponent four. For every fixed integer D≥0, the normalized count has a rational-coefficient expansion in h^(-1) through order D, with O_(Q,D)(h^(-D−1)) remainder. The finite enumeration below depends only on the actual group Q, not the height h. This is a constructive coefficient recipe, not an assertion of a closed formula for every coefficient.

**Tail control.** Use pair-sized runs and upper bound the relative composition weight of (a_1,...,a_j) summing to m by the reciprocal multinomial prod(a_i!)/m!, from sqrt(prod(2a_i)!/(2m)!)≤prod(a_i!)/m!. The latter follows by partitioning two disjoint m-element sets independently into the named part sizes. Keep the same exponential schedule factor c per extra run; constants below depend on c and D. The sum of weights of all ordered compositions is bounded, by the recurrence with reciprocal binomial coefficients. For all compositions with more than D extra runs, apply the recurrence inductively: if at least d extras are required, the remainder m−a must have at least d−1 extras and hence size at least d. The endpoint a=1 costs O(1/m) times the d−1 tail; a=m−v with bounded v≥d costs O(m^(-v)). Split at m/2 and use the reciprocal binomial tail (or isolate the first d endpoints on either side); this gives O_d(m^(-d)). Products over the fixed number of shores preserve this total-extra-run bound.

For any one shore, let s be the total number of pairs outside its largest run. If the largest is ≥m/2, its relative weight after summing the remaining composition and the position of the largest is O((s+1) / binom(m,s)); the remaining weighted composition sum is bounded and there are at most s+1 positions. Summing s≥D+1 up to m/2 costs O_D(m^(-D−1)), by isolating the fixed endpoints then using the decreasing reciprocal binomial tail. If every part is <m/2, a chronological prefix sum t lies in [m/4,3m/4]; splitting the composition there gives O(1/binom(m,t)) times two bounded composition sums. Summing over t is exponentially small. Thus for the desired expansion discard schedules with >D extra runs or with >D pairs outside the largest run of any shore. The discarded fraction is O_(Q,D)(h^(-D−1)).

**Finite orbit data.** For h>4D, each retained shore has a unique large run; the ordered small slots on it have total r_i≤2D. At any switch the visited set in a shore is either the explicitly named previously used small slots, or the whole shore minus the explicitly named unused small slots, according as its large run is unvisited or visited. A doubled hop t∈2G acts on the entire marked state. The full/empty baseline has to be preserved as a quotient set: if a full baseline shore were mapped to an empty one, at least h−4D discrepancies would remain regardless of the marked slots. Once the baseline is preserved, legality is exactly translation invariance of the signed small deviations. Within any run there are no constraints beyond distinct sites, since differences inside H double to zero.

The subgroup 2G is canonically isomorphic to Q by doubling a lift; its projection into Q corresponds to multiplication by two. Translation by every doubled hop stays within one 2G-coset. The orbits of this translation action have types Q/2Q; each type has h/|Q[2]| orbits. Indeed each orbit contains |Q| points and projects onto a coset of 2Q, while a fixed type contains |2Q|·h points. Fix in each orbit an origin projecting to the same representative of that type. Coordinates within an orbit are then elements of Q, on which a doubled hop acts by translation by its quotient difference. Hence the whole finite test at all switches needs only (1) which small slots share a translation orbit, (2) the orbit type, and (3) their coordinates in Q. All of these range over finite sets depending only on Q,D. Forbid duplicate physical vertices. Test the named signed deviations exactly at all switches.

If a successful pattern has b_tau different orbit names of type tau, the number of assignments of those distinguished names is the falling factorial (h/|Q[2]|)_(b_tau), after canonically naming orbit blocks by their first small slot. Each large run freely orders its remaining h−r_i sites, giving (h−r_i)! choices. Work unanchored within the first shore zero and divide by h; normalization by (h!)^q/h leaves the rational function
```
prod_tau (h/|Q[2]|)_(b_tau) / prod_i (h)_(r_i).
```
Enumerate the finitely many shore schedules, small-slot patterns and coordinates and sum that expression; divide by C(Q). Translation invariance preserves the anchor normalization even when shore zero is split. Every retained actual physical listing appears exactly once, so this finite rational function plus the proven tail gives the advertised expansion. The method also handles switches which move whole shores, because the baseline quotient test and the signed orbit test are distinct; it does not assume exponent four. Coefficients are rational functions of the exact combinatorics of Q and may differ at equal quotient order.
