# Exact minimum number of high marks needed for early Gilbreath extinction

Consider one zero run of length \(n\) in a binary row, bracketed by ones, and change selected zeros to 2. Work after the integer row is already ternary. Let \(\tau\) be the first difference row with no surviving 2 from that run. For \(1\le t\le n\), the minimum number of initial marks in a **nonempty** configuration with \(\tau\le t\) is
\[
 \min_{0\le j<t}\#\{\,0\le i<n:\ j\text{ is a binary submask of }i\,\}.
\]
A single Pascal column always attains the minimum. In particular, at dyadic length \(n=2^m\) the minimum is exactly \(2^{m-\lfloor\log_2 t\rfloor}\). Equivalently, with at most \(s\) marks, the earliest achievable extinction is \(2^{m-\lfloor\log_2 s\rfloor}\) on the dyadic run, for \(1\le s\le n\). For example, clearing a run of 1,024 sites by row 31 requires at least 64 coordinated marks; 1–63 marks cannot do it. This complements the [single-mark lifetime](https://github.com/eliottcassidy2000/math/blob/94e05094ca195b329ffd76f6068e3bc49b7c7fb2/05-knowledge/results/hardy_gilbreath_height_two_pulse_exact_lifetime_20261212.md). It is **unforced** extinction: the separately studied balanced-fold or binary deletion histories allow interventions during evolution.

## Identify the extinction code

A maximum 2 can descend only from an initial cone containing no 1, by the [maximum-cone rule](https://github.com/eliottcassidy2000/math/blob/e9b685aeef9a10e75d3c5a7b9e8c25c6547cc55f/05-knowledge/results/cauchy_gilbreath_exact_maximum_cone_pascal_kernel_20261212.md). Within the zero run the high marks evolve by ordinary adjacent XOR. Let \(h\) be their length-\(n\) bit vector. The left edge at all depths is \(P_n h\), where \(P_n\) is the lower Pascal matrix modulo 2. If the depth-\(t\) row is zero then all these edge bits in depths \(t,\ldots,n-1\) vanish. Conversely those edge bits are the invertible Pascal transform of the depth-\(t\) row, so their vanishing implies that whole row is zero. Because \(P_n^{-1}=P_n\), the vectors extinguished by time \(t\) are exactly the span of the first \(t\) columns of \(P_n\).

## A minimum-weight rule for punctured Pascal comparison matrices

More generally evaluate digit-binomial monomials
\[
 B_j(i)=\prod_{\nu}\binom{i_\nu}{j_\nu}\pmod p
\]
on any digitwise downward-closed set \(D\) of base-\(p\) words, with \(p\) prime and a fixed finite number of digits. Allow any set of columns \(j\in D\). The least nonzero Hamming weight in their span is the minimum weight of a single allowed column. This is a footprint-style statement; see [Wills's related work on punctured Boolean monomial codes](https://arxiv.org/abs/2608.24000). The following induction gives the rule directly for the numerical digit order and the Pascal columns used here.

Take a nonzero coefficient vector with largest numerical index \(j\). Its top digit is \(a\), and the expansion in the top evaluation digit \(x\) is \(\sum_{k=0}^a \binom{x}{k}g_k\), where \(g_a\) has leading lower index equal to the remaining digits of \(j\). For fixed lower evaluation digits, the fiber of allowable top digits in \(D\) is an initial interval. Whenever \(g_a\ne0\) on that fiber, the resulting polynomial has degree \(a\), so its number of nonzero values is at least the number of fiber digits \(\ge a\), by the root bound. Sum over each lower-digit slice associated with a top digit \(\ge a\). Those lower-digit slices are downward closed, so induction gives at least the number of slice points dominating the lower bits of \(j\). Together this is exactly the number of points of \(D\) dominating \(j\), which is the weight of \(B_j\). At one digit this is just the polynomial root bound on an initial interval; empty slices contribute zero. A single column proves sharpness. At odd \(p\) this is a Pascal matrix theorem, not an identification of uncontrolled integer absolute differences with addition mod \(p\).

For \(D=\{0,\ldots,n-1\}\) in the binary cube, Lucas identifies \(B_j\) with the columns of \(P_n\), so the result applies to the extinction code. In the full \(m\)-bit cube, a column weighs \(2^{m-\mathrm{popcount}(j)}\). The largest popcount for \(j<t\) is \(\lfloor\log_2 t\rfloor\), attained at \(j=2^{\lfloor\log_2 t\rfloor}-1\). This gives the closed form and its inverse sparsity-time bound.

All 153 nonempty parameter pairs \(1\le t\le n\le17\) were checked by exact enumeration of binary codewords. These checks do not assume or establish binary entry for the prime triangle.
