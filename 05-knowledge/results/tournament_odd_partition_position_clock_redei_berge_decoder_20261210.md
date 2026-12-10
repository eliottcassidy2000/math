# Decode the tournament Rédei–Berge invariant using only odd-partition clock marks

The open magnetic ports resolve endpoints, and the [position clock](magnetic_position_clock_redei_berge_first_six_collision_20261210.md) resolves any prescribed set of forward positions. It is not necessary to retain the \(2^{n-1}\) directional profiles to recover the Rédei–Berge invariant. One canonical marked set per partition of \(n\) into odd parts suffices, with an explicit triangular decoder.

For a composition \(\mu=(\mu_1,\ldots,\mu_k)\) of \(n\), put neutral marks at its \(k-1\) internal partial sums. In one traversal of the position clock apply phase \(+\theta\) to forward and \(-\theta\) to backward steps at the other \(n-k\) places. Keep zero phase at the neutral marks. Take the first full-support open coefficient (at \(-(n-1)\)), summing the endpoints, and normalize the real portal weights. Project onto the top harmonic \(n-k\). This gives exactly
\[
 B_\mu(T)=\#\{\text{vertex orderings whose contiguous blocks of sizes }\mu_j
                 \text{ are directed paths}\}.
\]
The boundaries between blocks are unrestricted. If \(n-k=0\) this is \(n!\) without probing. Otherwise \(n-k+1\) evaluations at \(\theta=\pi j/(n-k+1)\) suffice, because the available exponents differ by multiples of two. The clock is selfadjoint by taking the adjoint reverse transitions; between its two extreme ports the shortest walk takes every forward clock step. That movement is independent of whether each tournament comparison agrees with the ordering.


Gauss's [Gaussian prime-power readout](magnetic_tournament_one_phase_prime_power_readout_20261210.md) reduces this further to **one phase per partition**. Put \(m=n-k\), \(\pi=2+i\), choose \(r\) with \(5^{2r}>n!\), and evaluate at \(z=(\bar\pi/\pi)^r\). The normalized report has form \(P_\mu(z)=\sum_{e=0}^m t_e z^{m-2e}\). Then
\[
 5^{rm}P_\mu(z)=\sum_{e=0}^m t_e\bar\pi^{2r(m-e)}\pi^{2re}.
\]
After reduction modulo \(\pi^{2r}\), divide by the known unit \(\bar\pi^{2rm}\) to read \(t_0=B_\mu(T)\). Since \(\pi\) is over the split rational prime 5, the map of ordinary integers into \(\mathbb Z[i]/(\pi^{2r})\) has kernel \((5^{2r})\); the bound \(B_\mu\le n!\) recovers it exactly. This is an exact algebraic readout and trades phase evaluations for precision.

## Why odd partitions suffice

For a given vertex ordering and the fundamental quasisymmetric function with descents at its backward positions, the coefficient of \(x_1^{\mu_1}\cdots x_k^{\mu_k}\) is 1 if and only if its descents occur only at block boundaries. Thus \(B_\mu(T)\) is that monomial coefficient of \(U_{T^{\mathrm{op}}}\) in the arc-as-descent convention of [Grinberg–Stanley](https://arxiv.org/abs/2307.05569). The opposite has the same odd directed-cycle packings by reversing every cycle. Their power-sum expansion for tournaments then gives \(U_{T^{\mathrm{op}}}=U_T\), with only odd partitions in its power-sum support and coefficient \(2^{\#\text{nontrivial parts}}\) per such packing. Symmetry also gives the same \(B_\mu\) for any reordering of the parts of \(\mu\).

Write \(U_T=\sum_{\lambda\ \mathrm{odd}} a_\lambda p_\lambda\), and use only odd partitions also as rows \(\mu\). In
\[
 B_\mu(T)=\sum_{\lambda\ \mathrm{odd}} C_{\mu,\lambda}a_\lambda,\qquad
 C_{\mu,\lambda}=[x_1^{\mu_1}\cdots x_k^{\mu_k}]\prod_{j=1}^{\ell(\lambda)}p_{\lambda_j},
\]
the integer \(C_{\mu,\lambda}\) counts the ways to assign the indexed parts of \(\lambda\) to \(k\) bins with totals \(\mu_i\). It is zero unless \(\mu\) coarsens \(\lambda\). In particular ordered by decreasing number of parts the system is triangular; for equal numbers of parts it is diagonal with
\[
 C_{\mu,\mu}=\prod_d m_d(\mu)!.
\]
Process one row at a time from longest to shortest, subtract the contributions of already-known finer odd partitions, and divide by that explicit factorial. This recovers the odd-cycle packing spectrum, not merely its total. The number of distinct marked sets is the number of odd partitions, equal by Euler's product identity to the number of distinct-part partitions. This is an upper bound on reports, not a claim that this many is necessary for the subset of symmetric functions arising from tournaments, or that the underlying spectral subset calculation is efficient.

## Order-six example

Let \(b_\mu=B_\mu(T)\). The four odd-partition rows suffice at order six:
\[
 \begin{array}{rcl}
 a_{1^6}&=&b_{1^6}/720=1,\\
 a_{3,1,1,1}&=&(b_{3,1,1,1}-120)/6,\\
 a_{3,3}&=&(b_{3,3}-20-2a_{3,1,1,1})/2,\\
 a_{5,1}&=&b_{5,1}-6-3a_{3,1,1,1}.
 \end{array}
\]
The known collision whose difference is \(4(p_5p_1-p_3^2)\) changes the \((5,1)\) report by \(4\) and the \((3,3)\) report by \(-8\), while leaving the two finer reports unchanged. Thus the two marks isolate the 5-cycle and disjoint-triangle channels that the common phase summed together.
