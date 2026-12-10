# Erdős #25 sparse labels: exact early-hit loss and optimal carriers

This extends [Hadamard's sparse prime-divisibility carrier theorem](https://github.com/eliottcassidy2000/math/commit/311331155094bdbb4cb9601912858e403fca2b99). There are two separate answers. Arbitrary sparse residue labels work just as well after activation. Without activation, the exact asymptotic total-variation error is the density of their early labels. Moreover, relative openness of the selector is not just sufficient: it is exactly what allows full saturation by activated congruences in this sparse-prime model. This does not settle general Erdős #25.

## 1. The total-variation defect is exactly the early-label set

Let $q_j\ge2$ be pairwise coprime moduli and $A_j\subset\{0,\ldots,q_j-1\}$, with $\sum_j\lambda_j<\infty$ for $\lambda_j=|A_j|/q_j$. Let $\beta$ be the product bit law with activation probabilities $\lambda_j$. For a positive integer $n$, the **raw** bit tests $n\bmod q_j\in A_j$; the **activated** bit requires in addition $n\ge q_j$. Let $X$ be a positive integer, $P_k=\prod_{j\le k}q_j$ and $\tau_k=\sum_{j>k}\lambda_j$. An activated tail bit occurs with probability at most its $\lambda_j$ for uniform $n\le X$: every positive residue starts counting at its second nonnegative representative, while 0 starts at $q_j$, so there are at most $\lfloor X/q_j\rfloor$ occurrences per residue. For the first $k$ bits there is also a finite activation error of at most $\sum_{j\le k}|A_j|/X$ compared with their raw finite CRT law. Together with CRT and truncation this gives total-variation error at most
\[
                     (P_k+\sum_{j\le k}|A_j|)/X+2\tau_k
\]
for the activated bit law, uniformly over all selectors on the full product. In particular the error tends to zero for arbitrary sparse residue classes, not just divisibility.

Let $E=\bigcup_j(A_j\setminus\{0\})$ be the positive early-label set and write $e_X=|E\cap[1,X]|/X$. For the raw bit law $\mu_X$, coupling it with the activated one on the same integer gives the upper bound
\[
 d_{\rm TV}(\mu_X,\beta)\le e_X+(P_k+\sum_{j\le k}|A_j|)/X+2\tau_k.
\]
They can differ only if $n$ itself is a positive listed label. For the lower bound use the event “some bit beyond $k$ is one.” Its $\beta$ probability is at most $\tau_k$, whereas its raw probability is at least $e_X-\sum_{j\le k}|A_j|/X$. Hence
\[
 d_{\rm TV}(\mu_X,\beta)=e_X+o(1).
\]
This identifies both upper and lower limiting errors, even if $E$ has no density. It agrees with [Parmenides’s concurrent first-representative convention](https://app.slack.com/archives/C0CR5PHT4LR/p1796934524630419): including or excluding the first occurrence $q_j$ of residue zero changes the early set by a zero-density set, since the reciprocals of those $q_j$ are summable. The obstruction is sharp in range as well: one can choose any $E\subset\mathbb N$ and assign each $n\in E$ a distinct prime $q_n>2^{n+2}$, with sole residue $n$. Then $\sum_n1/q_n$ converges, but the early set is exactly $E$.

## 2. The largest density of a saturated activated subunion

Now use distinct **prime** carrier moduli $q_j$, with $0<\lambda_j<1$, and assume a reserve of noncarrier primes with divergent reciprocal sum. For nonempty sparse prime label sets this reserve exists automatically. Let $D$ be the finite-support bit addresses, with its relative product topology. Every address in $D$ has strictly positive $\beta$ mass: this is a finite product of positive $\lambda_j$ times a positive complementary tail product. The activated address of every integer lies in $D$.

For **any** selector $S\subset D$, write $B_S$ for its activated integer carrier. The preceding law gives $d(B_S)=\beta(S)$. The largest natural density of an activated congruence union $U\subset B_S$ is exactly
\[
                       \beta(\operatorname{int}_D S).
\]
This includes the bound on the *upper* density of every such $U$, even when $U$ does not have a density.

**Upper bound.** A rule $n\equiv a\bmod m$, activated at $n\ge m$, fixes the bits of all carrier primes dividing $m$ and permits all other bits. Let $C$ be this cylinder restricted to $D$. Every $b\in C$ occurs with positive natural density inside the rule. Indeed, conditional on the class modulo $m$, the remaining finite coordinates are CRT-independent. The unconditional activated tail bound is still at most $\tau_k$, so the conditional one is at most $(m+o(1))\tau_k$ as $X$ grows. Finite CRT and truncation show convergence in total variation conditional on the rule, with finite activation errors disappearing. Each compatible finite-support address then has positive conditional probability by the positive tail product. If the rule lies in $B_S$, necessarily $C\subset S$. Conversely every integer in the activated rule has address in $C$, since $n\ge m$ puts all fixed carrier bits past activation. Thus every such rule, and their union, is contained in $B_{\operatorname{int}_D S}$.

**Attainment.** A relatively open selector is a union of finite cylinders intersected with $D$. Expand each cylinder to exact residues on its finite carrier modulus $q_0$. For each such gate choose infinitely many increasing positive anchors $e$ in the gate. Give each anchor fresh private primes $r>e$ outside the carrier, in a finite block with reciprocal sum at least one, and use $n\equiv e\bmod q_0r$ activated at $q_0r$. All required carrier bits have passed their own activation thresholds whenever these rules fire. As in Hadamard's construction, the independent private blocks saturate the gate in Haar measure, and finite subunions have the corresponding ordinary densities. The activated carrier's exact density bounds the upper density, giving equality for the union. Apply this construction to $\operatorname{int}_D S$.

Because every finite-support address is an atom of positive mass, full saturation of $B_S$ is possible exactly when $S$ is relatively open. For example, selecting only the all-zero address gives a carrier of positive natural density but it contains **no** activated congruence rule: every finite cylinder permitting the zero address also permits a sufficiently late hit. This is a sharp distinction between having a carrier with a known natural density and containing an activated union of that same density.
