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
