# Wrapped front regret at every integer radix

[Riemann's binary calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/bf6bd5d8b6214902622808d7d3b52293d5689f23/abstract-concepts/erdos935-wrapped-register-front-cubic-ergodic-optimum.md) extends to every integer radix. For \(T_b(x)=bx\bmod1\) and front-only cubic regret \(f(x)=4x^3-3x+1\), the minimum lower limiting average and minimum upper limiting per-step regret are, for even \(b\),
\[
 6e^2,\qquad 6e^2+4e^3,\qquad e=1/[2(b+1)].
\]
Both are attained at the cycle \(1/2\pm e\). For odd \(b\) both are zero, because the half phase is fixed. This excludes the right-tail series from the cost.

## The global average bound for even \(b\ge4\)

Use \(d=x-1/2\), so \(F(d)=6d^2+4d^3\). Put
\[
 m_-=-24e^2-12e^2/(b-1),\quad
 m_+=24e^2-12e^2/(b-1),\quad
 \Delta=(4+24/(b-1))e^3.
\]
Take \(g(d)=m_-d\) on the negative half and \(m_+d+\Delta\) on the nonnegative half. Let \(R=F+g\circ T-g-6e^2\), with \(T\) acting in the centered coordinate. For \(0<|d|<1/(2b)\), the map is \(T(d)=bd-\operatorname{sgn}(d)/2\), so \(R\) is the convex tangent remainder at the cycle point of the same sign. This follows either by substitution or from \(F'(\pm e)+b m_{\mp}-m_\pm=0\) and \(R(\pm e)=0\).

Write \(z=|d|\). On the positive same-sign branch \(1/(2b)\le z<1/b\), the remainder starts nonnegative (the jump at the target zero is \(+\Delta\)) and increases, with derivative \(12z(1+z)+(b-1)m_+\). On the negative same-sign branch its initial deficit is at most \(\Delta\), and the derivative is \(12z(1-z)-(b-1)m_-\). It is therefore at least
\[
 (21/4)/b+24(b-1)e^2\ \ge\ 36be^2.
\]
The first inequality uses \(1/(2b)\le z\le1/b\) and the minimum of \(z(1-z)\) at the left endpoint; the second follows from \((12b+24)e^2\le 3/b\). As \(\Delta\le12e^3\), any negative remainder exits to a negative point with \(|T(d)|\le e/3\). At the single boundary \(d=-1/(2b)\) that maps exactly to zero, the actual choice \(g(0)=\Delta\) restores the tangent remainder, so this boundary does not need charging.

For \(z\ge1/b\), use \(g\ge0\), \(g(d)\le28e^2 z+12e^3\), and \(F(d)\ge4z^2\). Then \(R\ge4z^2-28e^2z-12e^3-6e^2>0\). The lower bound increases on this range, and at \(1/b\) it is positive since \(e\le1/10\), \(b\ge4\) and \(16(b+1)^2/b^2>7+1.2+6\).

The tangent remainder on the exit strip \(-e/3\le d<0\) is at least \((6-12e)(2e/3)^2>\Delta\). Add to \(g\) a nonnegative correction on that strip equal to the deficit of the unique incoming negative same-sign branch, zero when that deficit is absent. It cancels every negative \(R\); on the exit strip the loss of this correction is absorbed by the tangent remainder. At \(d=0\), \(T(d)=-1/2\) and \(R=g(-1/2)-\Delta-6e^2>0\), so no convention for \(\operatorname{sgn}(0)\) is required. The resulting bounded potential telescopes, proving the average bound. The radix-two case is the original binary proof linked above.

## Worst-depth price

For even \(b\ge2\), \(F(d)>6e^2+4e^3\) whenever \(|d|\ge1/(2b)\): check the negative boundary, where the cost is smaller, using \(z=e(1+1/b)\). At \(b=2\) use the direct values; at \(b\ge4\), \(6[(1+1/b)^2-1]>4e[(1+1/b)^3+1]\). If a forward tail strictly beats the cycle's worst price, it is confined to \(|d|<1/(2b)\). It cannot hit zero, which exits at the next step. The two central branches then alternate and their expanding two-step map has only one bounded alternating orbit, the cycle itself. This contradicts strict improvement.
