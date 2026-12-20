# Exact critical constants and logarithmic scales for all even two-hit interiors

The [critical fractional-cover law](https://github.com/eliottcassidy2000/math/commit/0962b71d9a96a0a25b21846698310be758969d57) gives the power and logarithm of the near-optimal volume. [Euler's first-logarithm constant](https://github.com/eliottcassidy2000/math/commit/7d5e857a336b5c456080cf346da0a7aaf4f939ed) prices the first case. For every \(j\ge1\), at the two-hit critical spacing \(s=e^{-\delta}=1/2\), take \(k=2j+3\) probes and fixed surplus horizon \(Z>0\). Then
\[
 \operatorname{Vol}\{U_*-U\le\varepsilon\}
 \sim \frac{4^{j+2}}{j!(j+2)!}\,
        \varepsilon^{j+2}(\log(1/\varepsilon))^j .
\]
In particular the constants are \(32/3\) at five probes and **\(16/3\)** at seven. The latter is the exact leading coefficient of the \(\varepsilon^4\log^2(1/\varepsilon)\) law.

There is also a joint distribution: the \(j\) logarithmic scales along the odd members of the interior matched pairs converge to the **order statistics of \(j\) independent uniforms**. The normalized pair products and two boundary leaks independently converge to uniform measure on a \((j+2)\)-dimensional simplex. Uniform probability on the surplus-gap simplex differs from Lebesgue volume by a global factor only.

## The deficit in paired coordinates

There are \(n=2j+2\) gap surplus coordinates, with \(\sum z_i\le Z\). Put \(w_i=1-e^{-z_i}\) and \(B=s^2=1/4\). For two required hits the score is the sum of single-gap factors minus adjacent products. At \(s=1/2\) the interior linear terms vanish, so the **exact** deficit is
\[
 U_*-U=B\left(w_1+w_n+\sum_{i=1}^{n-1}w_iw_{i+1}\right).
\]
Relabel the interior \(2j\) variables as \(u_1,v_1,\ldots,u_j,v_j\). Put \(b=\varepsilon/B\), \(T=\log(1/b)\); define matched-product loads \(q_\ell=u_\ell v_\ell/b\), log scales \(a_\ell=-\log u_\ell/T\), and boundary loads \(y_-=w_1/b,\ y_+=w_n/b\). In particular \(u_\ell=e^{-Ta_\ell}\) and \(v_\ell=q_\ell e^{-T(1-a_\ell)}\). Away from the measure-zero coordinate axes,
\[
 du_\ell\,dv_\ell = bT\,da_\ell\,dq_\ell,\qquad
 dw_1\,dw_n=b^2\,dy_-\,dy_+.
\]
The Jacobian from \(w\) to original \(z\) is \(\prod_i(1-w_i)^{-1}\), bounded on the fixed-surplus simplex. A bridge edge from pair \(\ell\) to \(\ell+1\) has normalized load \(v_\ell u_{\ell+1}/b=q_\ell e^{T(a_\ell-a_{\ell+1})}\). The boundary edges have normalized loads \(y_-u_1,\ y_+v_j\).

## Dominated convergence gives the exact normalized region

Every load \(q_\ell,y_\pm\) is in \([0,1]\); \(0\le a_\ell\le 1+|\log q_\ell|/T\) because \(v_\ell\le1\). For \(T\ge1\) the corresponding bounding region has finite measure, by integrability of \(1+|\log q|\) on \([0,1]\). The Jacobian remains uniformly bounded there on actual admissible schedules, and can be taken as zero outside the schedule domain.

For almost every fixed transformed point, if \(0<a_1<\cdots<a_j<1\) then all \(w_i\to0\), every bridge load and boundary edge load tends to zero, and the surplus constraint is eventually inactive. The limiting admissibility condition is \(\sum_\ell q_\ell+y_-+y_+\le1\), with original-coordinate Jacobian tending to 1. If an \(a_\ell>1\) and \(q_\ell>0\), its even coordinate eventually exceeds 1. If an adjacent order is reversed, its bridge load tends to infinity. These exclude almost every other point. Dividing volume by \(b^{j+2}T^j\), the limit is therefore the volume \(1/j!\) of the ordered uniform chamber times the simplex volume \(1/(j+2)!\). The same argument against bounded continuous test functions proves the asserted independent limit laws. Replacing \(T\) by \(\log(1/\varepsilon)\) changes no leading constant.

The ordered chamber is not a symmetry assumption: the bridge contacts force the ordering. Compare the [named Collatz first-hit record](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42), where an interior match has two named positions; the [wired tensor single-cycle comparison](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73), where joining slots introduces one extra contact; and the [Paley carry table](https://github.com/eliottcassidy2000/math/commit/6449c028342225c330dddd890c5aad4833f87034), where preserving the bridge determines which paired scales survive. This describes the critical fully spaced pulse model, not the set of exceptional prime starts.
