# One inversion-shell counterexample, and a proof of its Mallows counterpart

**Result.** The supplied \(51234\) witness refutes [Bevan–Threlfall (2024), Conjecture 22](https://arxiv.org/html/2312.01182v2#S5). The same q-factorial factorization proves their **Conjecture 28**, the Mallows version, for every consecutive pattern. The two assertions are about different ensembles; one being false does not prevent the other from holding strictly in the nondegenerate interior case.

## 1. Exact coefficient formula on the permutohedron

Let \(M_n(q)=[n]_q!=\prod_{j=1}^n (1+q+\cdots+q^{j-1})\); its coefficient at \(q^m\) counts the inversion shell \(m\) among the full permutation-order chambers. This is the same order grading as in the repo's [signed Schubert flags](../session59_f1_geometry_and_information_20261025/signed-flags/THEOREM.md), rather than an orbit on tournament isomorphism classes.

Fix a contiguous block of \(k\) positions and a prescribed relative order \(\pi\) with \(h=\mathrm{inv}(\pi)\). Partition the permutation by the concrete set of block values and the exact outside entries. In a fibre, replacing only the internal order of the block changes only internal inversions: each outside position is entirely before or entirely after the block. Thus every fibre contributes \(q^b M_k(q)\) unrestricted and \(q^{b+h}\) when it realizes \(\pi\). In weak-order language this is length-additive decomposition by the parabolic subgroup on the consecutive positions. The result is independent of the position of the block:
\[
\sum_{\sigma\in S_n} X_\pi(\sigma) q^{\mathrm{inv}(\sigma)}=
(n-k+1)\,q^h\,M_n(q)/M_k(q).
\]
Taking coefficient ratios gives the entire conditioned expectation. It only depends on \(n,k,h\). With \(k=5,n=7,h=4\) the marked polynomial is \(3q^4[6]_q[7]_q\). At \(m=7,8,9\) the pairs (marked count, shell size) are \((12,359),(15,455),(18,531)\), yielding exactly the supplied valley. Direct enumeration agrees. The 51234 intervals cannot both realize the pattern: the prefixes and suffixes of lengths 3 and 4 have different standardizations. Thus the same numbers are also the probabilities of at least one occurrence for this specific pattern at \(n=7\).

The coefficient formula also gives a finite-exact sweep. Through \(n=36\), the only failing sizes are \(7,8,10,11,13,14,15,16,17,18,19,21,23,24,29\); each has two failing \((k,h)\), always with \(k=n-2\), paired by value complementation. This is a bounded observation, not an all-size classification. At \(n=7\) the failing inversion counts are 4 and 6, giving 40 patterns of length 5; \(n=7\) is minimal subject to the conjecture's size condition. The replay computes every coefficient by exact integer convolution and checks for a strict increase after a strict drop.

## 2. Exponential tilting restores unimodality: proof of Conjecture 28

In the Mallows distribution with parameter \(q>0\), the same numerator is divided by \(M_n(q)\) as a value, not coefficientwise. This cancels the outside polynomial:
\[
\mathbb E_q X_\pi=(n-k+1)\frac{q^h}{M_k(q)}.
\]
Set \(t=\log q\) and let \(I_k\) be the inversion statistic of a Mallows permutation of size \(k\) with parameter \(e^t\). Direct differentiation of the finite sum gives
\[
\frac{d}{dt}\log \mathbb E_{e^t} X_\pi=h-\mathbb E_{e^t}I_k,\qquad
\frac{d^2}{dt^2}\log \mathbb E_{e^t} X_\pi=-\mathrm{Var}_{e^t}(I_k).
\]
For \(k\ge2\) the variance is positive for every finite \(t\); the mean increases continuously from \(0\) to \(\binom{k}{2}\). Hence if \(0<h<\binom{k}{2}\), there is a unique mode, with strict increase then strict decrease, given by matching the Mallows mean to \(h\). If \(h\) is either endpoint the function is monotone and the mode is at \(q=0\) or the \(q\to\infty\) boundary. Length one is constant; a pattern longer than the host is identically absent. Since \(q=e^t\) increases, this proves unimodality in \(q\), exactly as asked in [Conjecture 28](https://arxiv.org/html/2312.01182v2#S5). This establishes the asserted mathematical statement; no priority claim is made.

## 3. Which contractions genuinely preserve more than the first moment?

**Several marked intervals.** Group the prescribed windows into connected clusters under positional overlap. Each cluster occupies a contiguous interval and imposes a poset of inequalities on its positions. Let \(B_j(q)\) sum \(q^{\mathrm{inv}}\) over the local permutations satisfying that poset, and \(s_j\) be its length. Include each uncovered position as a free singleton. The exact global joint marked weight is
\[
M_n(q)\prod_j\frac{B_j(q)}{M_{s_j}(q)} .
\]
For the proof, now fix the concrete value set of **each** block. Between-block inversions depend only on those sets, so replacing their internal enumerators changes the weight by the displayed factor. This is an exact separator, not a bound on the cost of a general overlap-cluster enumerator. In particular the first-moment quotient discards dependence: \(15243\) has the same height as \(51234\), hence the same first moments on all inversion shells, but at \(m=9\) in \(S_7\) it occurs in 17 permutations rather than 18. The permutation \(1726354\) contains it twice.

**Cyclic coefficient projections.** For \(d\ge2\), a polynomial has uniform coefficient mass by exponent mod \(d\) iff it vanishes at all nontrivial \(d\)-th roots. Thus the marked polynomial is uniform modulo \(d\) iff \((k,n]\) contains a multiple of \(d\). Sufficiency follows from the corresponding \([j]_q\) factor. Necessity follows by testing a primitive \(d\)-th root, where the product vanishes only if some \(d\mid j\). The statement works for every \(d\), including powers of two. For the witness, mod 2 is exactly balanced for both the shell and the marked mass, whereas mod 4 has marked counts \((30,33,33,30)\) and unrestricted shell counts \((1260,1260,1260,1260)\). Even exact residue balance does not determine exact-height unimodality.

## 4. Scope of the linked computational results

The [CIRG assessment](https://cirg.org/statements/1/) and the [published lattice paper](https://github.com/anthropics/formal-math/blob/main/lattices/papers/01-quasi-polynomial-quantum-algorithms.pdf) describe a quantum asymptotic improvement on specified structured-lattice problems. CIRG reports a quasi-polynomial \(n^{O(\log n)}\) at fixed module rank in the growing cyclotomic degree, omitting polynomial input-length factors. It also says the algorithm is much more costly than previous approaches at current ML-KEM and ML-DSA parameter sets. The useful mathematical comparison here is which structure survives a quotient and how the remaining parameter scales: modular inversion-shell projection is a separate elementary calculation and gives no cryptanalytic reduction.

The attached Ramadan manuscript and its [Lean repository](https://github.com/zizorobotics/pvsnp-lean#abstract) describe an exact unrestricted solver but a polynomial worst-case bound for specified restricted families. In particular the unbounded hidden-parity suffix family always contains a translate of a fixed 26-clause contradiction, so recognizing it certifies UNSAT for the entire family without solving its arbitrary prefix. Exact unrestricted correctness, 75 benchmark passes, and bounds on selected operations do not supply an unrestricted polynomial execution bound; the paper itself lists unrestricted runtime and execution-level bit cost as open. The formalization strategy remains useful here: record an explicit separator, prove the exact identity it preserves, and state **separately** what the worst-case size of that representation is. No consequence for P versus NP is claimed.

Run `node verify.js` for exact small-shell counts, the overlap witness, the finite census, and the cyclotomic-phase example.
