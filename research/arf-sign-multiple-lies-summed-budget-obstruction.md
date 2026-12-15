# Several adversarial replies in the Arf-sign test

The [three-final-read obstruction for one lie](https://github.com/eliottcassidy2000/math/blob/2418d900e99677c1a0c59e42b31a3bec3c88b0bf/research/weil-arf-noisy-adaptive-three-final-reads-obstruction.md) extends to any number of wrong replies. The right quantity to retain when comparing two sheets is **the sum of their two remaining error allowances**, not a separate repetition budget for every coordinate.

Let \(q\) be a power of two and let
\[
f(x,y,z)=\operatorname{Tr}_{\mathbf F_q/\mathbf F_2}
 \left(\sum_{i=1}^U x_i y_i+\delta z\right),
\]
where \(\delta=0\) omits the radical variable and \(\delta=1\) includes it. Queries are adaptive \(\mathbf F_q\)-linear forms; at most \(e\ge1\) answers may be replaced. For \(U\ge2\), or \(U=1,\delta=1\), at least **\(U+2e+2\)** queries are required. Thus two binary symplectic pairs already need at least eight reads with two errors, whether or not there is an active radical. This is a lower bound; it does not assert a matching multiple-error protocol.

## Collision lemma

Two fixed inputs of opposite signs with remaining error allowances \(a,b\) can be kept on the same adaptive answer path for any number of queries at most \(a+b\). Whenever their truthful answers differ, report one input's value and charge the other input one error; there is always a remaining unit when needed. If the truthful answers agree, spend nothing. This also applies after earlier errors on one or both candidate histories.

## Proof

Suppose \(U+2e+1\) queries suffice. Take a truthful transcript after the first \(U\) reads on which the sign is still nonconstant. Such a transcript exists by the honest \(U+1\) lower bound, and an algorithm stopping earlier can be padded. The query forms on this path define \(A\); write \(K=\ker A\).

The next query \(B\) must give a constant clean sign on each of its value fibers: after it there are only \(2e\) queries, and two inputs sharing its answer would both still have all \(e\) errors. Set \(L=K\cap\ker B\). Constancy along translations by \(L\), throughout the clean affine \(K\)-fiber, implies \(L\) annihilates \(K\) under the polar form (scale over \(\mathbf F_q\) to remove the field trace). Since \(K/L\) has dimension at most one, the polar restriction to \(K\) is zero. The dimension bound for maximal isotropic subspaces forces \(\dim K=U+\delta\), \(\operatorname{rank}A=U\), and \(K\) contains the radical. The clean sign is now the trace of an affine linear function on \(K\) with nonzero linear part \(w\). The same scaling argument gives \(L=\ker w\) as a subspace of \(K\), and \(B|_K\) is nonzero.

Fix the reported value of \(B\) to be one attained by the clean fiber. Its corresponding sheet \(C\), a translate of \(L\), is uniformly signed and has no errors spent. All *other* clean \(B\)-value sheets can pretend to give this report by spending one error on \(B\); they are uniformly signed, and at least one has opposite sign. There is also a mixed-sign sheet \(M\), a translate of \(L\), obtained by spending one error on one of the first \(U\) replies and answering \(B\) truthfully. To see it, shifting the \(A\)-value by each coordinate basis vector changes the linear sign derivative on \(K\) by a basis of the functionals killing its radical. Some such change is nonzero on \(L\): this follows from \(U\ge2\), or from \(U=1,\delta=1\) when \(w\) is nonzero on the radical. Then scaling in \(L\) gives both trace signs on that sheet.

The second of the tail reads has only \(2e-1\) queries left after it. It must separate \(C\) from every opposite-sign, once-spent candidate: otherwise the collision lemma applies with allowances \(e,e-1\). In particular its restriction to \(L\) vanishes, or \(C\) and the uniformly opposite clean sheet would each realize the whole answer field. Its restriction to \(K/L\) cannot vanish too, as all the clean sheets would then share an answer. Therefore every second-read value different from the value on \(C\) is occupied by another, once-spent, uniformly signed clean sheet. The mixed sheet \(M\) is constant at this read and must take some value away from \(C\), hence shares one of those branches.

The third of the tail reads must now separate the uniformly signed sheet from every opposite-sign point of \(M\). If one pair shares a truthful answer, there are only \(2e-2\) queries left and both candidates retain \(e-1\) errors, a collision. But a linear read either maps the uniformly signed \(L\)-sheet onto the full answer field, or annihilates \(L\) and is constant on the mixed sheet. In the first case separation is impossible; in the second case either separation fails or the mixed sheet alone contains an opposite-sign pair with \(2e-2\) queries and allowances \(e-1,e-1\). Both contradict success.

This argument keeps the incompatible signed sheets named until the exact query at which they must separate. It is an information lower bound for this theta comparison, not a new descent condition in the Witt frame or a proof about its original Lean caller.
