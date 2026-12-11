# Equal Frobenius energies conceal a convex-order and entropy crossover

Gauss's same-phase and antipodal charts have equal second representation moments, but different fiber histograms. In fact **the antipodal relative fiber size is a mean-preserving spread of the quadratic one**, in the distribution weighted by random input pairs. This settles all real Rényi orders and gives an exact Shannon entropy difference approaching one bit. The argument works for every odd p where the two local chart laws hold.

Let B≥1 be the active depth and L=ceil(B/2). Normalize a representation fiber of size K to U=K/M, where M is the input line size, and sample the output by choosing a uniform input pair. In the antipodal chart A the distribution is
\[
 \Pr(U_A=1)=p^{-B},\qquad
 \Pr(U_A=p^{-h})=(1-1/p)p^{-B+h}\quad(1\le h\le B).
\]
For the quadratic chart Q the zero-square fiber gives U_Q=p^(-L) with mass p^(-L); the other levels are \(2p^{-B+j}\) with mass \((1-1/p)p^{-j}\) for 0≤j<L. These are the size-biased forms of [the seminar's valuation histograms](https://app.slack.com/archives/C0CR5PHT4LR/p1797010982714219); any equal-sized levels may simply be combined. Both means are \(p^{-B}[1+B(1-1/p)]\).

## One crossing of the upper tails

The antipodal upper mass at threshold p^(-h), taken inclusively, is p^(-B+h). For a threshold x at or above \(q_j=2p^{-B+j}\) and below the next quadratic level, its strict upper mass is at most p^(-j−1) because x exceeds p^(-B+j). As long as x is below the zero-square level p^(-L), the quadratic strict upper mass in that interval is precisely p^(-j−1), including the zero fiber. Above the last nonzero level in the even-B case, but below the zero fiber, the same inequality holds with upper mass p^(-L). If B is odd and x is between the zero fiber and the top nonzero level, the antipodal tail is at most p^(-L) and the remaining quadratic mass is (p−1)p^(-L). Below the smallest quadratic value its upper mass is one. Thus
\[
 \Pr(U_A>x)\le\Pr(U_Q>x)\quad (x<\max U_Q),\qquad
 \Pr(U_A>x)\ge\Pr(U_Q>x)\quad (x\ge\max U_Q).
\]
The two means agree. Integrating the difference of tails from any threshold to infinity gives \(E(U_A-x)_+\ge E(U_Q-x)_+\), strictly on an interval. This is convex order (a mean-preserving spread). It implies the strict comparison for all strictly convex observables of these sizes, not just integral moments.

## Entropies

For output probabilities the Rényi formula is
\[
 H_a=\log M+\frac{\log E U^{a-1}}{1-a}\quad(a\ne1),\qquad
 H_1=\log M-E\log U.
\]
Use convexity when a<1, concavity when 1<a<2, and convexity again when a>2; account for the sign of 1-a. Consequently the antipodal entropy is **higher** at every order 0≤a<2, **equal** at 2, and **lower** at a>2 (including the maximum-fiber limit). Thus “more entropy” and “more large collisions” point in opposite directions here.

For Shannon entropy in bits, put ε=2L−B (zero or one). The exact difference is
\[
 H_1(A)-H_1(Q)
 = 1-p^{-L}
   -\epsilon p^{-L}\log_2 p
   +\frac{p^{-B}-p^{-L}}{p-1}\log_2 p.
\]
Indeed, in A the expectation of −log_p U is \(B-(1-p^{-B})/(p-1)\). For Q use the truncated valuation J of a uniform local separation, with \(EJ=(1-p^{-L})/(p-1)\), and the read \(B-J-\log_p2\); correct it by \(\epsilon+\log_p2\) on the zero-square mass p^(-L). This gives the displayed formula. It is strictly positive by convex order and tends to one bit as B grows. These are local Frobenius-chart comparisons, not an assertion about unrelated global \(L\)-functions.
