# Erdős #25: the sharp cost of grouping nested CRT fibres

The [nested-neighbour rectangle criterion](https://github.com/eliottcassidy2000/math/commit/bb52a1d6e89a56125141ebf3f1054419637c4b83) needs \(O(1/\epsilon)\) rectangles. For covers that group **whole fibres**, the optimization is exactly a one-sided scalar quantization problem. A genuine two-colour divisibility construction attains excess \(1/(2K)\) with \(K\) rectangles and cannot do better in that grouping model. Thus the reciprocal order is not merely an artifact of equal width bins. This does not bound covers allowed to split individual fibres, or prove unrestricted Erdős #25.

## The exact scalar objective

Use the two independent Haar prime factors and write \(R_d\) for the right union of multiples attached to left divisor gate \(A_d\). Assume the \(R_d\)'s are nested modulo null sets. For a left address \(a\) let
\[
 S(a)=\sup_{d:a\in A_d}\mu(R_d),
\]
taking zero when there are no active positive-width fibres. The actual union has right section of measure \(S(a)\).

In a whole-fibre rectangle, group an index set \(I\), use \(\bigcup_{d\in I}A_d\) on the left and \(\bigcup_{d\in I}R_d\) on the right. Assign every positive-width fibre to some group; duplication cannot help. The width of group \(i\)'s right side is one number \(w_i\), at least the width of each assigned fibre. If \(\lceil s\rceil_{\bf w}\) is the least selected \(w_i\ge s\), the union's right section at every active \(a\) has measure at least \(\lceil S(a)\rceil_{\bf w}\). Conversely, given thresholds \(w_1\le\cdots\le w_K\) up through the largest possible width, assign each fibre to the least threshold above its width. Its actual enlargement can only be smaller than the threshold. Thus the infimum of the excess equals
\[
 \inf_{\bf w}\mathbb E\!\left[\lceil S\rceil_{\bf w}-S;\ S>0\right].
\]
Zero-width right fibres add nothing, since a nonempty divisor cylinder has positive width. The lower bound uses actual group widths; the upper bound only requires threshold upper widths, so no hypothesis of attainable cut heights is needed.

For a finite law with positive heights \(s_i\) increasing and masses \(p_i\), the cost of a bin \(i,\ldots,j\) is \(\sum_{h=i}^j p_h(s_j-s_h)\). Prefix sums and the elementary partition DP give the exact optimum. For arbitrary laws, randomize the origin of a grid with spacing \(1/(K-1)\), then append endpoint 1. Clipping can only reduce the mean overshoot, so some realization has excess at most \(1/[2(K-1)]\).

## An actual CRT family with uniform section widths

Partition primes into two infinite colours with divergent reciprocal sums in both, and list each colour. On one Haar factor define \(Z=\sum_{i\ge1}2^{-i}1_{p_i\mid a}\). The bits are independent. The mass of any fixed sequence is zero, since it is bounded by the product of \(1-1/p_i\), and every finite pattern has positive probability. Hence the law of \(Z\) is atomless with full support \([0,1]\). Its distribution function \(F\) is continuous and strictly increasing, so \(F(Z)\) is uniform.

Treat each finite set \(I\) of left primes as a gate \(A_I\) requiring those primes to divide the input. Give it right width \(r_I=F(\sum_{i\in I}2^{-i})\). On the other colour construct its own independent uniform \(U=F_{\rm right}(Z_{\rm right})\) in the same way. Take \(R_I=\{U>1-r_I\}\), which is exactly a union of divisibility gates: the strict inequality is certified by some finite partial sum above the threshold, and only its positive bits need to be required. These right supports are nested. Taking the supremum of \(r_I\) over active \(I\) recovers \(F(Z)\). Evaluating the left conditions at the integer \(n\) and the right conditions at \(n-1\) gives the stated two-colour row system with any finite activation delays. The [Davenport–Erdős marginal theorem](https://www.renyi.hu/~p_erdos/1936-04.pdf) then allows the finite rectangle upper bounds to be used on actual integer logarithmic averages.

For uniform \(S\), each bin of length \(\Delta_i\) contributes \(\Delta_i^2/2\). Their sum is at least \(1/(2K)\) by Cauchy, with equality for equal lengths. This gives the sharp whole-fibre rate on the actual CRT family.

More generally, for a continuous strictly positive density \(f\) of \(S\) on its full interval of support,
\[
 \lim_{K\to\infty} K\,(\text{optimal excess})=\frac12\left(\int\sqrt{f(s)}\,ds\right)^2.
\]
In a near-optimal partition the mesh tends to zero: the cost is \(O(1/K)\), and the minimum density bounds each bin's cost below by a constant times its squared length. Uniform continuity then makes its cost \((1+o(1))(\int_{\rm bin}\sqrt f)^2/2\), uniformly over these bins. Cauchy gives the lower bound, and choosing equal integrals of \(\sqrt f\) gives the upper bound.

Archive draws: the [nested-fibre criterion](https://github.com/eliottcassidy2000/math/commit/bb52a1d6e89a56125141ebf3f1054419637c4b83) supplied the section supremum; the [two-colour recurrent-core construction](https://github.com/eliottcassidy2000/math/commit/f5e0475119433238f4236e15c8fa2ff4b412b3b4) suggested engineering the two prime factors separately; the [discounted Turán gadget](https://github.com/eliottcassidy2000/math/commit/f78a7032d5e2673ead857751f6a1c5427e196e9f) suggested an exact optimization characterization rather than a bound for one chosen cover. The finite DP reproduced the balanced-bin formula on all 169 tested equally spaced discrete instances.
