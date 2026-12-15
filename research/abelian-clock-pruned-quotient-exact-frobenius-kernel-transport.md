# The normalization quotient forgets exactly the same inputs under p and Frobenius

Fix p and a finite abelian clock. Write Ω for the normalization, M for the maximal Frobenius order, T=Ω/M and F for the endomorphism induced by the named p-clock. Combining [Smith-stage pruning](https://github.com/eliottcassidy2000/math/blob/7853082b20ada81d99093a6a7d0aef96d3513ca5/research/abelian-clock-normalization-smith-prunes-character-tree.md) with [saturated marked image transport](https://github.com/eliottcassidy2000/math/blob/258748ff7951dc25cc4e6295701681595102802e/research/abelian-frobenius-clock-saturated-images-and-jordan-ledger.md) gives
```
ker(F^a:T→T)=T[p^a]   for all a≥0.
```
The resulting image towers are canonically isomorphic by F^a(x) ↔ p^a x. The isomorphism transports the stage transition F to multiplication by p. It need not identify the ambient subgroups of T.

Indeed let J_a be the character forest pruned a times. The colon theorem says that [x] is killed by p^a exactly when x|_(J_a) belongs to its compatible order. The named F^a pulls back from the same J_a; the source's shorter cyclic basis maps to a literal subset of the longer cyclic basis by T↦T^(p^a). Thus the pullback belongs to M iff the shorter prefixes satisfy the same order condition. Invertible coefficient Frobenius on the unramified factors preserves the condition. This proves equality of kernels for the same input, not just equality of the two kernel sizes. Both image groups are then quotients of T by exactly the same subgroup. The stage correspondence commutes because F^a(x) goes to F^(a+1)(x) on the marked side and p^a x goes to p^(a+1)x on the Smith side.

For example at p=3 on C63, the first marked kernel is the actual canonical T[3], of size 3^21, and the second kills everything; the surviving quotient has size 3^7. On C7×C3×C3, T[3]=T already. The statement concerns the finite normalization quotient, not a global shtuka.
