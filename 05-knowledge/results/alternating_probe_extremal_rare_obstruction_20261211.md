# How many three-cycle probes can be essential, and what survives after coverage?

**Proved.** In \(A_n\) (\(n\ge5\)), an inclusion-minimal generating family of three-cycles can have any size from \(\lceil(n-1)/2\rceil\) to \(n-2\). The extremal \(n-2\) supports are exactly the triples through one common pair. For random independent uniform three-cycle probes, the minimum obstruction after every label has been seen is instead a single isolated triple. In the critical window \(m=\lfloor n(\log n+c)/3\rfloor\), for fixed real \(c\),
\[
 \Pr(\langle g_1,\ldots,g_m\rangle\ne A_n\mid \text{all labels seen})
       \sim \frac{e^{-3c}}{3}\frac{\log n}{n^2}.
\]
On that residual event the generated group is \(A_3\times A_{n-3}\) with conditional probability \(1-o(1)\). These are common-frame results, not a rule for combining separate Frobenius cycle types or an integral index formula for higher \(A_n\).

## 1. Minimal full probes: a sharp range and its maximal witness

Use the support-hypergraph law behind the [Petersen seam](hadamard_petersen_paired_frobenius_and_triple_seam_20261211.md): three-cycles generate the product of alternating groups on the connected components of the 3-uniform hypergraph. To see the general step, if \(A_U\) is already generated and a new triple meets \(U\) in two points, conjugate by \(A_U\), which is transitive on unordered pairs for \(|U|\ge3\), to obtain all three-cycles on two old points and the new point. If the triple meets \(U\) in only one point, change that point by conjugation and multiply the two triples with the same ordered outside pair, taking the inverse of one. The product has two old points and one new one, so the preceding case brings in each new point in turn. Disjoint components commute, and both orientations of a support generate the same cyclic subgroup.

A connected spanning support family has a growing connected subfamily: start with one triple, and repeatedly choose a triple meeting the covered set and adding at least one new point. Each step adds one or two points. If the original family is inclusion-minimal, all its edges must occur in any such spanning subfamily. The count is therefore between the stated endpoints. Every integer \(k\) in that interval occurs: use a common anchor \(a\), one more common point \(b\), \(s=2k+2-n\) triples of type \(\{a,b,x\}\), and \(k-s\) triples of type \(\{a,x,y\}\). The slots \(x,y\) are everywhere private. Here \(1\le s\le k\). Connectivity is automatic and dropping any edge loses a private point.

If a minimal family has \(n-2\) edges, no pair of supports can meet in just one point. Such a pair could start a connected growth on five points, permitting a witness of at most \(2+n-5=n-3\) edges. Moreover all pairs of supports must meet: the intersection graph is connected, and the ends of any length-two path whose consecutive triples meet in two points have at least one point in common, so a shortest path between disjoint triples cannot exist. Thus every distinct pair of supports meets in two points. Start from \(abc,abd\). Any additional triple not containing \(ab\) lies in \(abcd\) and contains both \(c,d\); it then excludes any \(abx\) from outside \(abcd\). Since the total support is \(n\ge5\), there is a common pair. Accordingly there are exactly \(\binom n2\) unordered maximal-size support families, or \(2^{n-2}\binom n2\) unordered families of actual oriented generators. The \(n=5\) case is the earlier genuinely three-probe Petersen witness.

The [exact finite replay](../../04-computation/experiments/alternating_probe_obstructions_20261211.js) checks all 329,597 candidate supports of size \(n-2\) for \(n=5,6,7\). The counts of extrema are 10, 15, and 21. It also checks three small exact censuses of covered-but-disconnected ordered triple-support samples.

## 2. Random probes: the failure probability missed by an isolated-label test

Sample with replacement; a random orientation has no effect on supports. Write \(N=\binom n3\). For a specified \(k\)-set \(S\), the one-draw crossing and internal probabilities are
\[
  u_k=1-\frac{\binom{k}{3}+\binom{n-k}{3}}{N}
            =\frac{3k(n-k)}{n(n-1)},\qquad
  q_k=\frac{\binom k3}{N}.
\]
If a \(k\)-set with \(k\ge4\) is a component, its lines of support require at least two internal draws, and all other draws must avoid crossing. The union bound over \(4\le k\le n/2\) is therefore at most
\[
             \sum_{4\le k\le n/2}
                \binom nk \binom m2 q_k^2(1-u_k)^{m-2}
                        =O_c(\log^2 n/n^4).
\]
Here is the uniform estimate. For \(k\le n/\log^2 n\), the product \(\binom nk(1-u_k)^{m-2}\) is at most \(C_c^k/k!\), by expanding the exponent as \(-k\log n+O_c(k)\). Also \(m^2q_k^2\ll k^6\log^2 n/n^4\), and the corresponding factorial series converges. For larger \(k\le n/2\), \(\binom nk\le(e\log^2 n)^k\) whereas crossing suppression is at least \(e^{-(1/2+o(1))k\log n}\) in the exponent's rate. Even an extra \(O(m^2)\) factor is negligible. The same bound for \(k=3\) covers a repeated internal draw on an isolated triple. Two disjoint isolated triples have union a 6-set with at least two internal draws and no crossing; the sum of their intersection probabilities has the same \(O_c(\log^2 n/n^4)\) bound, multiplied by the at most ten partitions of a 6-set into two triples.

For a single specified triple with exactly one internal draw and all other draws outside it, the probability is exactly
\[
           \frac mN\left(\frac{\binom{n-3}{3}}{N}\right)^{m-1}.
\]
Conditional on this, the \(m-1\) outside draws are independent uniform triples on \(n-3\) points. Their number of unseen labels converges to Poisson with mean \(e^{-c}\), just as for \(m\) draws on \(n\) points: for each fixed \(r\), the factorial moment is \((n)_r[\binom{n-r}{3}/\binom n3]^m\to e^{-rc}\). Thus both relevant probabilities of complete coverage tend to \(e^{-e^{-c}}\).

Since \((\binom{n-3}{3}/N)^{m-1}=n^{-3}e^{-3c}(1+o(1))\), the sum over triples, with inclusion-exclusion error controlled above, is
\[
       \Pr(\text{all labels seen, nonfull})
        \sim e^{-e^{-c}}\, e^{-3c}\frac{\log n}{3n^2}.
\]
After removing the negligible cases of a larger small component, repeated samples on the same isolated triple, or multiple isolated triples, the remainder necessarily has one triple component and one connected complement. The group claim follows from the support law. In particular the residual contrast at a deterministic sample size is a concrete rate, not merely the usual statement that isolated vertices determine the connectivity threshold with high probability. For that standard broader result in the distinct-edge process, see [Cooley, Kang, and Koch](https://arxiv.org/abs/1502.07289). No literature priority for the above refinement is asserted.

## 3. Frobenius scope

In a fixed labelled \(A_n\)-Galois frame, a prime with three-cycle class supplies a uniform conjugate only if one explicitly samples uniformly among the primes lying above it (or introduces equivalent independent frame randomization). The class of three-cycles is a single \(A_n\) conjugacy class for \(n\ge5\), since an odd transposition on two fixed points lies in its full symmetric centralizer. Randomizing the lift makes the uniform support model exact for any such prime choices; separate rational-prime Frobenius classes alone do not specify joint supports. The everywhere-local-isomorphism examples and the direction-sensitive 3-adic gluing are distinct predicates. Nor does the Petersen pair test determine the rare covered obstruction at higher \(n\); that requires retaining the full connected-component information.
