# Exact book cap when each A vertex omits one endpoint on each shore

This closes a full parameter family containing [the mandatory one-page example](https://github.com/eliottcassidy2000/math/commit/1c73c6dd5721eed0a46792904b88391a4d9992a1) in the shared-host #600/#1033 model. Take shore sizes a,b,c, b,c≥2, with B×C complete and each A vertex adjacent to all but one vertex of B and all but one vertex of C. No balance or divisibility is assumed.

For i=1,…,b put U_i=i⌊a/b⌋+max(0,i−b+(a mod b)); similarly V_j for C. These are sums of the i or j smallest balanced omission counts. The exact minimum cap on a B–C spine is
```
max(a−U_1−V_1,  max_(i,j) [a−floor((a+(j−1)U_i+(i−1)V_j)/(ij))]).
```
To get the overall maximum book optimum take the maximum of this with b−1 and c−1. The inner maximum needs at most **nine** index pairs: i∈{1,b−(a mod b),b} and j∈{1,c−(a mod c),c}.

**Proof.** Each A vertex specifies an omission pair. Let n_ij be its multiplicities, with row totals u_i and column totals v_j. On B–C spine ij the book has a−u_i−v_j+n_ij pages by inclusion-exclusion. A target cap K thus reduces to the integer transportation problem with cell capacities K−a+u_i+v_j, requiring these all to be nonnegative. For nonempty subsets I,J of sizes i,j, the standard flow cut reads
```
U(I)+V(J)−a ≤ ij(K−a)+j U(I)+i V(J),
```
where the left side is the amount necessarily routed from I into J. Empty sets impose no extra condition, and integer max flow attains these cuts. Rewrite the inequality as a+ij(K−a)+(j−1)U(I)+(i−1)V(J)≥0. For fixed i,j it is tightest for the smallest omission counts on each shore (their sum must be used in the test). Every vector of nonnegative integers of a fixed sum has each smallest-k sum no more than the balanced vector's smallest-k sum: balancing a pair separated by ≥2 cannot decrease any such minimum. Thus if *any* omission margins work, the balanced margins work too, including the cell nonnegativity test. Substituting those balanced margins and rearranging gives the formula. An A–B edge has c−1 pages and an A–C edge b−1, independently of the omission matrix.

To reduce the index search, U_i and V_j are affine on either side of their breakpoints. On each resulting rectangle the fraction inside the floor is a constant plus terms C/i, D/j, E/(ij); it achieves its minimum at a corner, by holding one index fixed at a time. The floor is monotone so the same search suffices after rounding.

For (a,b,c)=(5,4,4), the cut (i,j)=(3,3) forces cap 4, as in the original example. A nonsquare example is (7,5,6), where the (3,5) cut forces cap 6. All 12,960 triples a≤40, 2≤b,c≤19 agree between the full cut formula and the nine-corner version. This is a sharp statement for the stipulated host, not the unrestricted Erdős conjectures.
