# A linked marked deck reconstructs weight classes with logarithmic depth

The [one-mark XOR readout](slack_seminar_one_mark_parity_span_exact_reconstruction_20261210.md) has a hierarchy. It gives an exact subspace at each marking budget, then a finite bound on when the remaining fibers must disappear. Unlike the flat decks, these readings must keep **consistent site labels** across deletion experiments.

Let \(D\subset\mathbb F_2^t\) be a dependency code and let \(C_w=\{u\in D:|u|=w\}\). For a mark set \(R\) define
\[
s_{w,R}=\bigoplus_{\substack{u\in C_w\\u_i=1\ (i\in R)}}u.
\]
A linked deck of depth \(d+1\) recovers all \(s_{w,R}\) with \(|R|\le d\). For a coordinate \(j\), its bit is the parity of the number of words that are one on \(R\cup\{j\}\). Inclusion-exclusion recovers this parity from the counts of words zero on the various subsets of \(R\cup\{j\}\), each of which is just a shortened weight ledger. This naturally generalizes the unconditioned weight-class XOR. At each stage the span of the read vectors is known and can be retained while deeper probes target only the unresolved part.

**Logarithmic recovery bound.** If \(C_w\) has \(M\) words, then the vectors \(s_{w,R}\) for \(|R|\le\lfloor\log_2 M\rfloor\) span the entire span of \(C_w\). Hence depth \(1+\lfloor\log_2 M\rfloor\) suffices for that weight class (and only the classes needed to span \(D\) need be used).

For the proof, if a linear functional \(\ell\) kills all the read vectors but not the class span, the nonempty set
\[
T=\{u\in C_w:\ell(u)=1\}
\]
has vanishing parity sums against every squarefree monomial of degree at most \(d\). Any nonempty set with this property has at least \(2^{d+1}\) points. This elementary Boolean degree bound follows by induction: at \(d=0\) the cardinality is positive and even. For \(d\ge1\), choose a coordinate on which the set varies. Both half-sets have all parity sums of degree at most \(d-1\) zero, by multiplying their monomials by that coordinate or by one plus the coordinate. Both halves are nonempty; apply the induction bound to each one. With \(d=\lfloor\log_2 M\rfloor\), the lower bound exceeds \(M\), a contradiction.

The threshold is sharp for this **parity-span method** in general, not necessarily for reconstruction with all nonlinear information. For the simplex code with all nonzero words in one class, any nonzero linear functional cuts that class in an affine hyperplane of its \(k\)-dimensional parameter space. Its sums against every polynomial of degree less than \(k-1\) vanish, because the corresponding Boolean cube has \(k-1\) free coordinates. Thus all the parity-span vectors are zero until degree \(k-1\), requiring \(k\) linked marks for this particular method. The full unmarked spectrum of that code can nevertheless identify it through other arguments.
