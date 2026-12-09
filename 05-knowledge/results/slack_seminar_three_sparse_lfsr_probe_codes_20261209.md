# Three-sparse probes from a reversible shift register

The [complete two-sparse probe table](slack_seminar_two_sparse_probe_budget_complete_table_20261209.md) closes the pairwise case. At sparsity three, a primitive three-term feedback rule can attain the unrestricted **Hamming bound** for distance three. This connects the seminar's probe problem to the old shift-register and local-rule themes, rather than only raising a degree count.

Let a finite field \(\mathbb F_q\) have a primitive trinomial
\[
 P(X)=X^m+aX^k+b,\qquad 0<k<m,\quad ab\ne0 .
\]
If \(n=r+m\le(q^m-1)/(q-1)\), there are \(n\) three-sparse readings of \(r\) coordinates with distance at least three. If \(m\) is the smallest integer satisfying \(r+m\le(q^m-1)/(q-1)\), this length is optimal even with no sparsity restriction.

## The recurrence builds low-fanout generators

Let \(\alpha\) be a root of the primitive trinomial in \(\mathbb F_{q^m}\). As parity-check columns take \(1,\alpha,\ldots,\alpha^{n-1}\), written in an \(\mathbb F_q\)-basis. The first \(m\) are independent. All columns are nonzero and projectively distinct because \(\alpha\) has order \(q^m-1\), and the first positive exponent for which \(\alpha^j\in\mathbb F_q^\times\) is \((q^m-1)/(q-1)\). This parity check gives distance at least three.

For every \(0\le i<n-m\), put generator coefficients \(b,a,1\) in positions \(i,i+k,i+m\). This row is in the code because it is multiplied by \(\alpha^i P(\alpha)=0\). The \(r\) rows are independent by their successively new largest positions and therefore generate the full code. A physical probe coordinate appears in at most three generator rows—once in each of the three roles—so reading it is three-sparse in the hidden inputs. The usual distinct-column parity-check bound gives \(n\le(q^m-1)/(q-1)\) for any linear distance-three code of redundancy \(m\), proving optimal length at minimum redundancy.

More generally a primitive polynomial with \(s\) nonzero terms gives an \(s\)-sparse probe design by the same proof. This is a construction contingent on the feedback polynomial, not a statement that primitive trinomials exist in every degree or that the three-sparse bound fails when none exists.

## Concrete binary ranges

[The replay](slack_seminar_three_sparse_lfsr_probe_codes_20261209.cjs) checks that binary trinomials \(X^m+X^k+1\) have full state period for \((m,k)=(3,1),(4,1),(5,2),(6,1),(7,1),(9,4),(10,3),(11,2),(15,1)\). Shift by multiplication by \(X\) and check that 1 returns after precisely \(2^m-1\) steps; visiting every nonzero residue also certifies the quotient is a field. Thus Hamming-optimal three-sparse readings are obtained, for example, at every rank \(2\le r\le120\), using \(m=3,\ldots,7\) as appropriate. At \(r=7\), eleven readings suffice, while the two-sparse binary table gives twelve. At larger covered ranks the improvement approaches a change from \(1.5r\) readings to \(r+O(\log r)\).

Each recurrence relation is a three-slot check, but the observable sparsity is a separate fact: fanout is at most three in the chosen input basis. Keeping this distinction is what lets the feedback construction answer the probe budget.
