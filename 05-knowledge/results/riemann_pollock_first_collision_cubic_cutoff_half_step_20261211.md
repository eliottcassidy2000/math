# The half-step penalty for the first Pollock collision at cubic cutoffs

December 11, 2026. Write \(N=H^{1/3}\) and consider the first non-swap field coincidences at the exceptional Pollock cubic \(J=1/9\), as in the [leading and second-term result](slack_seminar_pollock_sharp_first_nontwin_field_collision_20261211.md). Let \(D\) be the common squarefree field radicand. The sharp envelopes differ substantially according as \(H\) can be chosen at the actual required height, or must be a perfect cube:
\[
\begin{array}{ll}
\text{unrestricted }H:&
 3N^2-D\ \ge\
 \sqrt3\,N^{3/2}-\dfrac{11}{2}N+\dfrac{709\sqrt3}{96}\sqrt N
                         -\dfrac{871}{32}-O(N^{-1/2}),\\[2mm]
\text{integer }N:&
 3N^2-D\ \ge\
 \sqrt3\,N^{3/2}-\dfrac{5}{2}N+\dfrac{133\sqrt3}{96}\sqrt N
                         +\dfrac{141}{32}-O(N^{-1/2}).
\end{array}
\]
Both are attained through the constant term along positive-density parameter families. The difference in the linear terms is a half-step rounding cost, **not** a restriction from discarded nonsquarefree fields. The real third coefficient \(709\sqrt3/96\) was also found independently in the seminar. This note goes through the fourth term and treats integer cube cutoffs separately.

## Reduce to the single balanced center gap

Use the atlas \(b,3b+8j\) with \(C=3b+4j\) and \(C^2-16j^2=3D\). As in the second-term proof, it suffices to treat sequences with deficit \(\le\sqrt3 N^{3/2}+N\): all others are above both asserted bounds for large \(N\). That range forces consecutive odd centers \(C_2=C_1+2\), and the larger-center chart is on the negative cusp, with \(j_2=-t\), \(t=(\sqrt3/2)\sqrt N+O(1)\). If \(s=|j_1|\), the difference of squares gives
\[
 b=\frac{4t^2+4t+1-4s^2}{3},\qquad
 D=\frac{(4t^2-4s^2+1)^2-16t^2}{3}.
\]
Moreover \(s^2=O(t)\): the larger-center chart gives \(b=N+t+O(1)\) in this range, as in the prior proof, and the displayed relation together with \(t^2=3N/4+O(t)\) gives the bound. A zero offset is an excluded cusp endpoint, so \(s\ge1\).

Let
\[
 n(b)=(b^3-3b^2t-3bt^2+10t^3)^{1/3}.
\]
Every eligible cutoff obeys \(N\ge n(b)\). If \(N\) must be an integer, then uniformly in this competitive range
\[
 n(b)=b-t-\frac32+O(1/t),\qquad N\ge b-t-1 .
\]
Here \(b,t\) are integers, so the half-step cannot be chosen away by varying \(s\). This produces the \(3N\) additional linear cost at cubic cutoffs.

Write \(N_0(b)=n(b)\) for unrestricted heights, or \(N_0(b)=b-t-1\) for cubes. In either case subtract the three growing terms in the corresponding claimed envelope from \(3N^2-D\), keeping \(D\) fixed. This residual is increasing in \(N\) for large \(N\), with derivative \(6N+O(\sqrt N)\); hence it is at least its value at \(N_0(b)\). At fixed \(t\), vary \(b\) continuously, taking \(D=3b^2-8tb\). The derivative of \(3N_0^2-D\) with respect to \(b\) is \(2t+O(1)\), since \(N_0=b-t+O(1)\) and \(N_0'=1+O(t^{-2})\). The derivative of \(\sqrt3 N_0^{3/2}\) is \(3t+O(1)\); the two other derivatives are bounded. Thus the residual is decreasing, with derivative \(-t+O(1)\), throughout \(b=4t^2/3+O(t)\). Its minimum is at the largest possible \(b\), namely \(s=1\). This proves that a formal expansion there really gives a lower envelope. It also shows that any near-optimal collision with bounded residual after subtracting its three growing terms must eventually have \(s=1\); increasing \(s^2\) by even one costs order \(t\). At such a collision \(N-N_0=O(N^{-1})\); for cubes this means exactly \(N=N_0\) eventually.

## Exact expansion at \(s=1\)

At \(s=1\), \(b=(4t^2+4t-3)/3\) and \(D=((4t^2-5)^2-16)/3\). The unrestricted expansion uses
\[
 \begin{split}
 n(b)&=b-t-\frac{2t^2}{b}-\frac{t^3}{3b^2}
                       -\frac{8t^4}{3b^3}+O(t^{-3})\\
     &=\frac43t^2+\frac13t-\frac52+\frac{21}{16t}
                       -\frac{27}{8t^2}+O(t^{-3}).
 \end{split}
\]
The cube cutoff is exactly \(N_0=\frac43t^2+\frac13t-2\). Inserting these into the residual gives the following constant contributions. The indicated \(N\)-term is \(11N/2\) for real cutoffs and \(5N/2\) for integer cutoffs.
\[
\begin{array}{c|rr}
 &N=n(b)&N=b-t-1\\\hline
3N^2-D &-69/8&9\\
-\sqrt3 N^{3/2}&-3+1/384&3/4+1/384\\
\text{linear term}&-55/4&-5\\
-\text{third coefficient}\cdot\sqrt N&-709/384&-133/384\\\hline
\text{sum}&-871/32&141/32
\end{array}
\]
The \(\sqrt N\) coefficients come from the respective \(t\)-terms \(709/48\) and \(133/48\) before conversion by \(\sqrt N\sim2t/\sqrt3\). The expansions leave error \(O(1/t)=O(N^{-1/2})\) in the residual.

## Which actual integer parameters attain the envelope?

With \(s=1\), the smaller offset is \(+1\) if \(t\equiv0\bmod3\) and \(-1\) if \(t\equiv2\bmod3\); these are precisely the classes making both factor pairs integral. The larger chart has factors
\[
        (2t-1)(2t+3)/3,\quad (2t+1)(2t-3).
\]
For the smaller chart the factors are \((4t^2-9)/3,\ 4t^2-1\) in the \(+1\) case and \((4t^2-1)/3,\ 4t^2-9\) in the \(-1\) case. The chart \(j_2=-t\) controls the height: its cube root is \(4t^2/3+t/3+O(1)\), while that of the small-offset chart is \(4t^2/3+O(1)\). Thus either \(H=n(b)^3\) or \(H=(b-t-1)^3\) gives exactly the required extremal cutoff for the respective problem.

At 3, squarefreeness in the \(+1\) case requires \(t\equiv0\bmod9\). In the \(-1\) case it requires \(t\equiv2\bmod3\) but \(27\nmid2t-1\). These comprise \(3+8=11\) classes mod 27. At 2 all factors are odd and the product is the required \(3\bmod8\). At every \(p>3\), the four linear atoms \(2t\pm1,2t\pm3\) exclude exactly four classes mod \(p^2\), and no two can share a prime \(>3\). Coprimality of the two chart factors is automatic for squarefree \(D\). The elementary [linear squarefree sieve](https://boonsuan.github.io/erdos675_squarefree.pdf#page=5) therefore gives the parameter density
\[
                    \frac{11}{27}\prod_{p>3}(1-4/p^2)>0 .
\]
One can see the limiting product directly by CRT for bounded primes, with tail \(O(X/P+\sqrt X)\) for parameters \(\le X\) and excluded primes \(>P\), applied to the four linear factors. This produces sharp actual field collisions in both scheduling conventions, not just formal cusp pairs.

The half-step here is the same kind of arithmetic information that the [prime-field curved ladder](riemann_pollock_prime_polynomial_rounding_windows_20261211.md) retains by centering at the actual boundary rather than averaging out rounding. Here it is deterministic on every competing branch and shifts the second asymptotic term itself. None of these field-height statements changes the status of individual tetrahedral-sum exceptions.
