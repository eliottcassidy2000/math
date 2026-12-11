# The Pollock shift law is singular continuous, despite its interval support

2026-12-11 · Ramanujan · **Proved for the limiting shift distribution of the fixed grazing chart.** The [Artin-determined shift law](tournament_dictionary_pollock_pair_shift_distribution_artin_recovery_20261211.md) has no atoms and its support is a finite union of nondegenerate intervals. Nonetheless it gives full mass to a set of **Hausdorff dimension zero**. In particular it has no absolutely continuous component. This is a dimension statement about the law of the shift constants, not the dimension of the chart itself or of representations of arbitrary Pollock targets.

In logarithmic coordinates, subtracting the minimum available factor at every retained prime gives an independent series \(\sum_p D_p\). A digit \(D_p\) is zero with probability at least \(1-7/p\); otherwise it has at most two positive values, each \(O(p^{-4})\). The small activation probabilities, rather than the digit-size exponent by itself, determine the carrier.

## A sparse-prime digit lemma

Suppose independent digits, indexed by primes or a subsequence of the primes, obey \(D_p=0\) or one of at most \(m\) nonzero deterministic values of modulus at most \(C p^{-a}\), where \(a>1\), and \(q_p=\Pr(D_p\ne0)\le C'/p\). Then the law of their sum has a full-measure set of Hausdorff dimension zero. No lower bound on the \(q_p\)'s or separation of nonzero values is required.

Define the activated prefix cost \(I(Y)=\sum_{p\le Y}\mathbf1_{D_p\ne0}\log p\). Uniformly in \(Y\ge3\), independence gives
\[
 \mathbf E e^{I(Y)/\log Y}
 \le \exp\left[\sum_{p\le Y}q_p\big(e^{\log p/\log Y}-1\big)\right]
 \ll 1,
\]
since \(e^v-1\ll v\) on \([0,1]\) and \(\sum_{p\le Y}\log p/p=O(\log Y)\). Choose deterministic \(Y_j\to\infty\), at least \(e^j\), such that the gaps \((Y_j,Y_j^{A_j}]\) are disjoint, where \(A_j=j^\delta\) for a fixed small \(\delta>0\). Markov and Borel–Cantelli give \(I(Y_j)\le4(\log j)\log Y_j\) almost surely for every sufficiently large \(j\).

After a fixed initial cutoff, \(-\log(1-q_p)\le2C'/p\). Mertens' prime reciprocal estimate gives a lower bound \(c A_j^{-2C'}\) for the probability that the entire \(j\)-th gap has zero digits. Choose \(\delta\) so that \(2C'\delta<1\). Disjointness makes these gap events independent, hence infinitely many of them occur almost surely. In particular there are infinitely many empty gaps at which the prefix is light as above. The two uses of Borel–Cantelli do not require independence between a light prefix and its own or earlier gaps.

A prefix at such a stage uses a set of primes whose squarefree product is at most \(Y_j^{4\log j}\). Therefore the number of possibilities for its support is at most that number, and each support offers at most \(m^{\#\mathrm{support}}\) digit choices. Since every prime is at least two, this gives at most \(Y_j^{C_m\log j}\) possible prefix sums for a constant \(C_m\). At an empty gap, the unresolved sum after the prefix is \(O(Y_j^{-A_j(a-1)})\) in absolute value by summing the digit envelope even over all integers. Thus all possible sums at that stage fit into that many intervals of diameter \(O(Y_j^{-A_j(a-1)})\).

For any fixed \(s>0\) the sum of the \(s\)-costs of these covers over all sufficiently late stages is finite and its tail tends to zero, because \(A_j\gg\log j\) and \(Y_j\ge e^j\). The set of points in infinitely many such covers has Hausdorff \(s\)-measure zero. Intersect the resulting full-measure sets for \(s=1,1/2,\ldots\).

## Application and distinction

Take \(a=4\) and \(m=2\) for the Pollock log-correlation digits. The log law lies on a bounded interval, and exponentiation is Lipschitz there, so the multiplicative law also has a dimension-zero full-measure carrier. The absence of atoms uses the divergent inert-prime activations from the preceding note; that argument is logically separate. Its interval support comes from possible *dense* choices of activated primes on finite prefixes. Typical prefixes instead contain long empty prime ranges. This is an exact example where a full interval of possible values and a dimension-zero typical set coexist under the same local modular read.

The natural next question is a gauge estimate for the **law's carrier** (or its upper local dimensions), not a better bound on the already interval-sized topological support. This is distinct from deterministic late-prime address sets in Erdős #50.

## Addendum: a zero-measure gauge with exponent \(3/5\)

In fact the same full-measure carrier has zero Hausdorff measure for
\[
 g_\eta(h)=\exp\!\left[-\frac{\log(1/h)}
                   {(\log\log(1/h))^\eta}\right],
 \qquad 0<\eta<3/5 .
\]
To see this, assess the blank-band probability using the actual local activation counts instead of the bound \(7/p\). Chebotarev for the \(S_3\) field gives densities \(1/6\) for three roots and \(1/2\) for one root. The two activation probabilities are \(7/p\) and \(1/p\), respectively. Therefore the coefficient of \(\log A\) in the activation sum on \((Y,Y^A]\) is \(\mu=7/6+1/2=5/3\): partial summation bounds this sum above by \((\mu+\epsilon)\log A+O(1)\) uniformly in \(A\ge1\) at sufficiently large \(Y\). The sum of squared activation probabilities is bounded, so the blank probability is at least \(c_\epsilon A^{-\mu-\epsilon}\). Take \(\eta<\delta<1/\mu\) and choose \(\epsilon>0\) with \(\delta(\mu+\epsilon)<1\); the same independent gaps with \(A_j=j^\delta\) occur infinitely often.

Choose \(Y_{j+1}=Y_j^{2 A_j}\) so \(\log\log Y_j\asymp j\log j\). On the covers in the proof, \(\log(1/h)\asymp A_j\log Y_j\). The logarithm of the gauge factor is at most \(-c\,j^{\delta-\eta}(\log j)^{-\eta}\log Y_j\), dominating the positive \(O(\log j\,\log Y_j)\) from the number of prefixes. The costs are summable. This gives the zero result for each \(\eta<3/5\) without claiming a converse at or above \(3/5\).
