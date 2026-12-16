# Two carry digits in the balanced Moore-57 branch matchings

2026-12-16. Conditional on a Moore(57,2) graph and an arbitrary balanced 28|28 mark on each of the 57 branches at a root. This imports the [marked overlap loss from Gilbreath](https://github.com/eliottcassidy2000/math/blob/bede9baa80f33dd050d7ebd7c4447c6f371731c1/research/gilbreath-pascal-overlap-pooling-next-digit.md) and the [octavic separation of local power digits from valuations](https://github.com/eliottcassidy2000/math/blob/2a0ff4fe375c9de6046a105011f995be942b1de9/research/octavic-even-address-sharp-rational-pair-power-depth.md). On this finite graph the transfer is a new conditional restriction on **each named matching**, not a nonexistence proof or a change to the unconditional support-count floor.

Let H be the graph of mixed matchings on the 57 branches, and e_ij in [0,14] be the least number of vertices moved out of one 28-half by that matching after allowing a total sign switch; take e_ij=0 for a clean matching. Let F be the graph joining pairs at distance at least three in H, including pairs in different components. Suppose F is connected. This is automatic if H has an isolated branch, or if its maximum degree is at most five: the union of any two closed radius-two neighborhoods then has at most 52 vertices, so a common far branch exists.

**Results.**
- The odd exchange counts form an Eulerian subgraph supported on edges that belong to triangles of H.
- If all exchange counts are even, the edges whose exchange count is 2 mod 4 likewise form an Eulerian subgraph supported on triangle edges.
- In particular, when H is triangle-free with F connected, **every mixed matching has e in {4,8,12}**. Its squared one-direction leakage has minimum 24/49, rather than 27/196. Moreover two mixed routes into the same intermediate branch require a matched disagreement-overlap carry, described below.

## The two support constraints

Use the [named route identity](https://github.com/eliottcassidy2000/math/blob/c2e73812bb507ea7e15faadbc14a67eca8dd4000/research/moore57-four-branch-mixed-path-parity-veto.md), namely B²+B=56I on the branchwise zero-sum spaces. Between distinct branches there are 56 terms in the marked correlation equation (one direct and 55 two-step). A direct step has correlation ±(14−e)/14. If a route has one clean step, it has the same formula with the defect of its other step; two clean steps count defect zero.

For i,j with no common H-neighbor, every term has at most one mixed step. Multiply by 14 and reduce mod two. With d_i=sum_k e_ik mod two, the resulting equation is
```
e_ij+d_i+d_j=0 (mod 2).
```
The sums exclude i,j in the two-step terms, removing the ij contribution twice, which makes no difference. Along F, e_ij=0, hence d_i=d_j. Connectivity makes d constant. The sum of all d_i is zero by handshaking, and the number 57 of branches is odd, so d_i=0. It follows that odd e are allowed only on edges with a common neighbor, and their odd subgraph has all degrees even.

When all e are even, repeat the same calculation mod four. Every baseline signed 14 is 2 mod four and their total is 56·2=0 mod four. Signs on the even defects disappear mod four. Dividing the resulting congruence by two gives the preceding equation with e replaced by e/2. The same connectivity/handshake proof finishes the second assertion. A triangle-free H first forces all e even and then all e divisible by four.

## The actual overlap carry

For a two-step route i–k–j with both steps mixed, bring the two marked sign vectors to branch k and choose their signs separately so their correlations with k's mark are nonnegative. Let M_i,M_j be the two disagreement sets against that same sign vector; their sizes are 2e_ik,2e_jk. Write I_k(i,j)=|M_i intersect M_j|. The rescaled route correlation, up to its known product of signs, is
```
14 − e_ik − e_jk + I_k(i,j).
```
This is the exact symmetric-difference loss, with a genuine cross term not determined by the two edge magnitudes. When triangle-free H and connected F force e into multiples of four, repeating the full route identity mod four yields
```
sum_(k common H-neighbor of i,j) sign_k · I_k(i,j) = 0 (mod 4).
```
Every baseline contributes 2 mod four and all single defects vanish. If H has no 4-cycle, every H-common neighbor is unique, and therefore **the pairwise intersection of the two disagreement sets is divisible by four**. At a branch k with three or more mixed neighbors, the local binary disagreement code is doubly even (all generator weights are multiples of eight, and pair intersections are even). It is triply even iff every marked triple intersection is even: inclusion–exclusion for symmetric differences gives the triple term with coefficient four, and all terms of order at least four have coefficient divisible by eight. Pairwise divisibility is thus not a reason to discard the next comparison digit. The higher triple condition is not asserted for Moore graphs.

A useful separation from the [octavic dyadic-index law](https://github.com/eliottcassidy2000/math/blob/50021c485c6f8bfaa67616d6bd3bd17fb5ae6a12/research/octavic-fixed-field-return-real-and-local-distribution.md) is that a global clock relation can be exact while different addresses remain incompatible. The far graph supplies the exact connected transport here; the local overlap tests are on the named middle branch. The existing marked-rank and coclique methods remain independent.
