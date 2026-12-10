# The endpoint chain insertion has an exact Smith block, not only a determinant recurrence

Gauss's [infinite determinant sign counterexample](tournament_endpoint_determinant_sign_counterexample_infinite_20261210.md) uses a transitive chain inserted after a marked vertex. The same operation has an exact integral block theorem for **every** tournament, requiring no indegree hypothesis and no extra seed computation.

Let \(H\) be the integer Hamiltonian endpoint matrix of \(T\), fix a marked old vertex \(v\), and let \(A=\sum_s H_{s,v}\). Assume at least two old vertices. Insert \(p_1\to\cdots\to p_k\) with \(v\to p_i\) and \(p_i\to u\) for every old \(u\ne v\). Let \(H_k\) be the new endpoint matrix. Then
\[
 \boxed{\ H_k\ \text{is integrally row/column equivalent to}\ H\oplus A I_k.\ }
\]
Moreover in the common row/column order with the old vertices first and \(v\) first,
\[
 \det H_k=(-A)^k\det H.
\]
In particular for a strong seed the rank rises by exactly \(k\), so the nullity, if nonzero, persists over the rationals. Over a field of characteristic dividing \(A\), the rank stays exactly that of the seed and the nullity rises by \(k\). More generally the cokernel over the integers is the old cokernel direct summed with \(k\) copies of \(\mathbb Z/A\mathbb Z\), with the usual free interpretation at \(A=0\). The theorem does not claim that a strong singular seed exists.

## Explicit integral elimination

A listing can use chain vertices only in an increasing initial run and/or an increasing run immediately after \(v\), since \(v\) is the only old vertex beating the chain. Order the *main* columns as the old columns with \(v\) replaced by \(p_k\); order the *side* columns as \((v,p_1,\ldots,p_{k-1})\). Leave row order unchanged. This column permutation has sign \((-1)^k\): swap \(v\) with \(p_k\), then move \(v\) past the other \(k-1\) chain columns.

* In the old rows there is exactly one chain run, immediately after \(v\). For a main old end \(t\ne v\), erase that run, recovering any old \(s\)-to-\(t\) path. For end \(p_k\), erase the terminal run, recovering any old \(s\)-to-\(v\) path. All side entries vanish. Thus the upper blocks are exactly \((H,0)\).
* In the bottom-right side block, the column ending at \(v\) has only its top entry \(A\), for start \(p_1\). For column \(p_j\) with \(j<k\), a start \(p_i\) requires two nonempty runs with an old path ending at \(v\) between them. If \(j<i-1\) there is a missing chain vertex fitting neither run. At \(j=i-1\) there is exactly one partition of the chain into the two runs. Every entry is an integer multiple of \(A\), since each legal chain partition permits every old path ending at \(v\) (none can also start at \(v\), because there are at least two old vertices). The block is \(A U\) with \(U\) unit upper triangular over the integers, including when \(A=0\) by using the combinatorial run counts to define \(U\).
* For bottom row \(p_i\) and old end \(t\ne v\), the main entry equals \(2^{k-i}\sum_{s\ne v}H_{s,t}\): chain vertices smaller than \(i\) must be in the later run, each larger vertex can independently go into either run, and a possibly empty later run is permitted. The old path cannot start at \(v\) because the initial chain run ends by stepping into an old vertex other than \(v\). In main column \(p_k\), the entry is \(2^{k-i-1}A\) for \(i<k\) (force \(p_k\) into the terminal run) and zero for \(i=k\). In particular that entire column of the bottom-left block is divisible by \(A\).

Subtract from bottom row \(p_i\) the integer multiple \(2^{k-i}\) of the sum of old rows other than \(v\). This kills all its main entries except possibly in column \(p_k\), where the remainder is still a multiple of \(A\). The old rows have zero side entries, so the side block is unchanged. Apply the integer unimodular column transformation \(U^{-1}\) on the side columns, then subtract integer multiples of those columns from column \(p_k\) to clear its entire bottom part (if \(A=0\) it was zero already). These operations have determinant one. The resulting matrix is \(H\oplus AI_k\), proving both assertions.

Strongness persists from every strong seed: a strong tournament has a spanning directed cycle, and the arc leaving \(v\) on it can be replaced by \(v\to p_1\to\cdots\to p_k\) followed by that arc's old target. The proof actually gives preservation whenever such an old directed Hamiltonian cycle is provided, without needing to recover it from the endpoint matrix.
