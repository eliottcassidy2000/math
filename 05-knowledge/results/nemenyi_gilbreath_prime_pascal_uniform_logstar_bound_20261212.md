# A uniform log-star lower bound for the prime Gilbreath Pascal diagonal

Let \(q_0=3,q_1=5,\ldots,q_{N-1}\) be a prefix of the odd primes and let \(c_d\) be the rightmost entry at depth \(d\) of their half-gap difference triangle. Write \(\log_2^* x\) for the number of base-two logarithms needed to reach at most 1. For an absolute constant \(C\), uniformly in every integer \(H\ge0\) and every \(N\),
\[
 \#\{d\ge H:c_d\text{ odd}\}\ \ge\
 \max\left(0,\left\lfloor
     \frac{\log_2^* q_{N-1}-\log_2^*(H+2)-C}{2}
 \right\rfloor\right).
\]
This quantifies the [qualitative prime-specific annular theorem](./gilbreath_prime_pascal_annular_support_erdos_20261212.md). The lower bound is extremely slow; it does not show that a safe next gap includes the actual next gap, or control holes in the [integer fold criterion](./ramanujan_gilbreath_next_gap_pascal_capacity_20261212.md).

## Placing the four runs with a controlled cutoff

We use the short-interval placement furnished in the proof of [Maynard, *Dense clusters of primes in subsets*, Theorem 3.3 and equations (6.24)–(6.25)](https://doi.org/10.1112/S0010437X16007296). In the proof, before summing over starting primes, the positive-count intervals are \([qn,qn+\eta\log x]\) with \(x\le n\le2x\). Specializing to \(q=4\), and taking the allowed constant for \(m\ll\log\log x\) smaller if necessary, the lower bound on the number of intervals is positive uniformly. Equivalently, for some constants \(c>0,X_*\), for every \(X\ge X_*\) each of the classes 1 and 3 has a string of at least \(\lfloor c\log\log X\rfloor\) consecutive primes, contained entirely in \([X,3X]\). To see positivity directly from (6.24), choose the cluster size parameter \(k=\exp(O(m))\) with implicit constant fixed and take \(m\le c\log\log X\) small enough that \(k^5=o(\log X)\); then \(x/[4^k\exp(O(k^5))]\to\infty\).

At any such \(X\) with \(2^k\le\lfloor c\log\log X\rfloor\), use four disjoint intervals with starting points \(X,4X,16X,64X\), and the four alternating residue classes. The span of their prime **indices** is smaller than \(256X\), just by counting integers. Set \(K\) to the least integer with \(2^K>256X\), so \(2^K\le512X\). By the earlier inverse-Pascal seam lemma, every endpoint later than \(256X\) has a support index \(b=d+1\) with \(k\le v_2(b)<K\). For completeness, the inverse transform expresses the mod-four prime bit at reversed index \(t\) by \(\bigoplus_{b\subseteq t}y_b\), where \(y_b=c_{b-1}\bmod2\) for \(b>0\). At most one boundary of a dyadic \(2^K\)-block cuts the four runs. Two intact opposite runs are in the same block; choose the position in each that is divisible by \(2^k\) in reversed coordinates. Their two inverse-Pascal sums differ, so some participating support index has zero low \(k\) bits and a differing bit below \(K\). Thus it is in the advertised annulus, independently of the endpoint phase.

## Counting disjoint annuli

Start at the least \(k_0\) with \(2^{k_0}\ge H+1\), and take \(X_0\) of the form \(2^{\,2^{A(H+2)}}\) with a sufficiently large absolute \(A\). Having found the annulus \([k_i,K_i)\) at scale \(X_i\), choose \(k_{i+1}=K_i\) and \(X_{i+1}=2^{\,2^{A X_i}}\) (integer rounding is harmless). Then \(2^{k_{i+1}}\le512X_i\), so the interval lemma at \(X_{i+1}\) provides every required run when \(A\) is large enough. The annuli do not overlap, and their witnesses have \(d\ge H\).

To make the iterated-log accounting independent of the constants, choose \(B\ge256\) and \(B>A+2\), increasing it if necessary. For \(v_i=BX_i+B\) we have \(256X_i\le v_i\) and \(v_{i+1}\le 2^{2^{v_i}}\), by double logarithms. Thus \(\log_2^* (256X_i)\le 2i+\log_2^* v_0\) and \(\log_2^*v_0\le \log_2^*(H+2)+O(1)\). If exactly \(J\) thresholds \(256X_i\) have been passed by \(q_{N-1}\), apply the last inequality at \(i=J\), the first unfinished threshold. This gives \(J\ge(\log_2^*q_{N-1}-\log_2^*(H+2)-O(1))/2\) up to integer rounding, which proves the bound.

Each certified odd integer pays at least one unit into the next-gap capacity. The step that would matter for the full conjecture is to force enough weight on a much shorter arithmetic scale, or couple this lower bound to a local upper bound for the remaining integer folds.

