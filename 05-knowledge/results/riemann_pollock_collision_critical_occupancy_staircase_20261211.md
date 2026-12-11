# The thin windows inside Pollock’s collision transition

December 11, 2026. Let \(E(N)\) be the sharp continuous non-swap collision deficit envelope of the [algebraic height calculation](slack_seminar_pollock_sharp_first_nontwin_field_collision_20261211.md), and for an admissible squarefree common field \(D\) write
\[
             G(N,D)=3N^2-D-E(N),\qquad H=N^3 .
\]
The [wide occupancy law](gauss_pollock_first_collision_envelope_occupancy_20261211.md) concerns windows with \(G\le K N\). Here are the next two levels of resolution. On real heights there is a finite sum of **linear ramps** on the \(\sqrt N\) scale. On cube cutoffs there is a **discrete staircase** in an \(O(\sqrt N)\) window around the \(3N\) gap. Both come from the small offset \(s\), not from a fresh continuous rounding phase. This is about ratio fields at \(J=1/9\), not representations of individual integers.

## Exact density attached to a fixed rail

For a fixed integer \(s\ge1\), put
\[
       P_s(t)=\prod_{\epsilon,\eta=\pm1}(2t+2\epsilon s+\eta).
\]
The relevant squarefree field is \(P_s(t)/3\). Set
\[
\begin{split}
 \sigma_s&=\gamma_s\prod_{p\ge5}d_p(s),\\
 \gamma_s&=\frac1{27}\#\{t\bmod27:t^2+t+1\equiv s^2\bmod3,\
                                3\mid P_s(t),\ 27\nmid P_s(t)\},\\
 d_p(s)&=
 \begin{cases}
 1-2/p,&p\mid s,\\
 1-1/p-2/p^2,&p\mid 4s^2-1,\\
 1-4/p^2,&\text{otherwise}.
 \end{cases}
\end{split}                                                   \tag{1}
\]
This is the natural density in the large-offset parameter \(t\) for this fixed rail.

To verify (1), the larger-center chart on the negative cusp has
\[
 b=\frac{4t^2+4t+1-4s^2}{3},\qquad d=3b-8t,\qquad D=P_s(t)/3 .
\]
The smaller-center chart has offset \(\epsilon s\), and its two factors are \(((2t)^2-(2s+\epsilon)^2)/3\) and \((2t)^2-(2s-\epsilon)^2\). Whenever the displayed congruence in \(\gamma_s\) holds, one of the two signs makes the latter chart integral; if \(3\mid s\) both do. Both charts have the required odd parity and \(D\equiv3\bmod8\). Their factors are coprime whenever \(D\) is squarefree. For fixed \(s\), the larger-center chart controls the height for all large \(t\) because its cube root is \(4t^2/3+t/3+O_s(1)\), versus \(4t^2/3+O_s(1)\) for the smaller.

At \(p\ge5\), a repeated root of the product modulo \(p\) excludes the entire class, whereas an isolated root excludes just one lift modulo \(p^2\). If \(p\mid s\) there are two doubled roots; if \(p\mid4s^2-1\) there is one doubled root and two isolated ones; otherwise all four are isolated. At 3 we divide by exactly one factor of 3; at 2 the product is odd. The CRT over bounded primes followed by the [linear squarefree tail bound](https://boonsuan.github.io/erdos675_squarefree.pdf#page=5) \(O_s(T/P+\sqrt T)\) proves the density. For example \(\gamma_1=\gamma_2=11/27,\ \gamma_3=1/9\); only \(p=5\) supplies the exceptional odd factor for \(s=2\), and only \(p=5,7\) do so for \(s=3\).

## Real heights: a finite-ramp law

For fixed \(K>0\), the Lebesgue measure in \(N\in[X,2X]\) of the cutoffs having at least one non-swap collision with \(G(N,D)\le K\sqrt N\) tends to
\[
 \boxed{\frac{\sqrt3\log2}{24}
       \sum_{s\ge1}\sigma_s\left(K-\frac{2\sqrt3}{3}(s^2-1)\right)_+.}       \tag{2}
\]
All indicated sums are finite for fixed parameters. The \(\sqrt N\)-scale windows almost vanish individually, but their total length stays bounded away from zero.

Indeed the [second-cutoff expansion](riemann_pollock_first_collision_cubic_cutoff_half_step_20261211.md), with \(s\) fixed instead of set to one, gives at the first real admissible height \(N_*=n(b)\)
\[
       G(N_*,D)=\frac{2\sqrt3}{3}(s^2-1)\sqrt{N_*}+O_s(1).       \tag{3}
\]
Only bounded \(s\) can enter the present band. In the competitive center-gap-two regime the residual derivative along the first-height curve is \(-t+O(1)\) in \(b\), and \(db/d(s^2)=-4/3\); hence the excess over \(s=1\) is at least a constant times \((s^2-1)t\), uniformly in the whole prior range \(s^2=O(t)\). By the algebraic envelope, at \(s=1\) the excess is zero at the first height. Holding \(D\) fixed instead, \(dG/dN=6N+O(\sqrt N)\). For each allowed \((t,s)\) the interval of eligible \(N\) therefore has length
\[
 \frac{\bigl(K-\frac{2\sqrt3}{3}(s^2-1)\bigr)_+}{6\sqrt{N_*}}+O_s(X^{-1}).
\]
These intervals are disjoint for large \(X\): changing \(t\) changes \(N_*\) by order \(\sqrt X\), and changing a bounded positive \(s\) at fixed \(t\) changes it by a nonvanishing constant. The admissible \(t\)'s range from \((\sqrt3/2)\sqrt X+O(1)\) to \((\sqrt6/2)\sqrt X+O(1)\). Using (1), partial summation against \(1/\sqrt{N_*}\sim \sqrt3/(2t)\) gives \(\sigma_s(\sqrt3/4)\log2+o(1)\), proving (2).

There is a thinner bonus: for **fixed absolute width** \(K>0\) in \(G\), only \(s=1\) survives. The real \(N\)-measure is asymptotic to
\[
        \frac{K\sigma_1\sqrt3}{12}(1-2^{-1/2})X^{-1/2}.
\]
For **integer heights \(H\), not restricted to cubes**, the number with cube roots in \([X,2X]\) is instead asymptotic to
\[
        \frac{K\sigma_1\sqrt3}{12}(2\sqrt2-1)X^{3/2}.
\]
At the attaining heights the excess is exactly zero. Each \(N\)-interval has width \(K/(6N_*)(1+o(1))\), or width \(K N_*/2(1+o(1))\) in \(H\). Rounding these disjoint \(H\)-intervals to integers costs only \(O(\sqrt X)\). This distinguishes integer height from the much coarser integer-cube-root filtration.

## Cube heights: the fixed-\(\tau\) staircase and the next endpoint

Fix real \(\tau\). The number of **integer** \(N\in[X,2X]\) admitting \(G(N,D)\le3N+\tau\sqrt N\) is
\[
 \boxed{ \frac{\sqrt6-\sqrt3}{2}\sqrt X
         \sum_{\substack{s\ge1\\ (2\sqrt3/3)(s^2-10)<\tau}}\sigma_s
                      +o(\sqrt X). }                          \tag{4}
\]
Below the first stair there are no such large cube heights. At \(\tau=0\) the three rails \(1,2,3\) give the exact \(K=3\) threshold described independently in the seminar. The strict inequality at a jump is intentional.

For fixed \(s\) the first integer cutoff is \(N_c=(4t^2+t-2-4s^2)/3\), by the half-step formula. Direct substitution gives more precisely
\[
 G(N_c,D)
    =3N_c+\frac{2\sqrt3}{3}(s^2-10)\sqrt{N_c}
            +5s^2+\frac{213}{8}+O_s(N_c^{-1/2}).               \tag{5}
\]
For example the cube-chart third and fourth coefficients before subtracting the unrestricted envelope are \((69+64s^2)\sqrt3/96\) and \(5s^2-19/32\), from the quadratic formula for \(N_c\) and the quartic for \(D\). The corresponding envelope coefficients are \(709\sqrt3/96\) and \(-871/32\), giving (5).

Only bounded \(s\) can contribute here, by the same derivatives at the first cube cutoff; in the larger competitive range the residual after subtracting \(3N\) increases by order \((s^2-1)t\) from its \(s=1\) value. No later integer cutoff can contribute because it adds order \(6N\). Distinct bounded rails give distinct integers \(N_c\) at fixed \(t\), and different \(t\)'s are separated by order \(\sqrt X\). This proves (4) using the unweighted version of the density sum. More generally, on a jump at \(\tau=(2\sqrt3/3)(s^2-10)\), allowing an extra fixed \(\zeta\) in the bound adds that rail if \(\zeta>5s^2+213/8\), and does not if \(\zeta<5s^2+213/8\). The exact double equality would require the next term.

The same offset thus yields a ramp when we vary a real height and a stair when we record the integer cube root. This is another instance of the phase distinction in the [prime-field height ladder](riemann_pollock_prime_polynomial_rounding_windows_20261211.md): averaging a continuously varying parameter first can erase an entire arithmetic scale.
