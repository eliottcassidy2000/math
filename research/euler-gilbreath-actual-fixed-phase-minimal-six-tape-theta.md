# Six actual prime tapes already give the fixed-phase order-three obstruction

The [nine verified accepted tapes in phase 271](https://github.com/eliottcassidy2000/math/blob/75a506847482d11d3d875f35aafebe6b40744c71/research/gilbreath-actual-fixed-phase-crown-three-torsion-completed.md) contain an exact six-tape torsion core. It is the same theta shape as the [mixed-phase theta](https://github.com/eliottcassidy2000/math/blob/f59e89aedc244bce431c21b9cc8304fb994b1abd/research/nemenyi-gilbreath-actual-prime-theta-board-three-torsion.md), now with every root in the original fixed phase.

```
prefix  suffix  label  actual root
3263    453436    1    127405557782851
3263    615436    2    308138266721941
3263    435436    0       118168431421
5423    453436    0        93181304641
5423    615436    1        93592581661
5423    435436    2       328201591681
```

These six have Smith factors 1,1,1,1,1,3, and form the **unique inclusion-minimal torsion board within the nine verified accepted tapes**. None of the other three tapes is needed, including the additional 3245453436 occurrence.

## Integral explanation without enumerating masks

View a tape as a prefix–suffix edge with thin label j in Z/3. Its row is the relation a_prefix−b_suffix+c_j=0; changing the suffix sign leaves Smith data unchanged. Unit elimination on a spanning forest removes the prefix and suffix variables off one root per component. The residual rows are the signed thin-label sums along the cycles. One may take c_0=0 since subtracting a common thin-label value is an integral change absorbing it into the prefix variables.

On the three theta paths, the differences of the upper and lower thin labels give c_1, c_2−c_1, and −c_2. Equating these gives the coefficient rows (2,−1) and (1,1), with determinant 3 and a unit entry. Together with the four forest pivots this gives the asserted Smith list. A proper theta subgraph has at most one cycle. Its row is, up to sign, one of (2,−1), (1,1), and (−1,2), all primitive. Thus every proper subset of the six tapes is torsion-free.

The three other verified tapes form the path 453436–3245–633436–3623 in the prefix–suffix graph, attached to the theta at just the suffix 453436. They never create a cycle, even in a subboard. Their forest pivots cannot either supply or repair torsion. This proves uniqueness among all subsets of the nine accepted types.

This is a fixed-phase realization by separate consecutive-prime blocks with the linked exact primality certificates. It does not certify integer additive placement, or the conjecture about the infinite leading column.
