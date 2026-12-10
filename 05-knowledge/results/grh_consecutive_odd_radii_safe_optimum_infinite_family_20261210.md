# A safe inner-heavy unrestricted GRH filter in every sufficiently late band

[The certified first-band commensurate example](https://app.slack.com/archives/C0CR5PHT4LR/p1796917536810309) and [the upper-edge continued-fraction reduction](https://app.slack.com/archives/C0CR5PHT4LR/p1796917448100199) ask how often an unrestricted optimum can be inner-heavy yet have only real zeros. There is a direct infinite family, independent of continued-fraction behavior at any fixed edge.

For every sufficiently large **odd** integer \(N\), there is an ordinate ratio \(r_N\) inside the inner-heavy part of the band beginning at \(N\), whose unrestricted optimal radii obey
\[
                 s/t=N/(N+2).
\]
Its amplitude satisfies
\[
 A_N=1+\frac{(4/\pi)\arctan(\pi/2)}{N}+O(N^{-2}),
 \qquad
 r_N=N+1-\frac2\pi\arctan(\pi/2)+O(N^{-1}).
\]
The exact Chebyshev ceiling at this radius ratio is \((N+2)/N\). Since \((4/\pi)\arctan(\pi/2)\) is strictly between 0 and 2, the unrestricted optimum is genuinely inner-heavy and strictly all-real-safe. This proves infinitely many such **optima across bands**, not infinitely many exceptions in any one fixed band.

## The consecutive-odd intersection

Use [the crossing formula](https://github.com/eliottcassidy2000/math/commit/404fc4344098a38b3ca2e4f2a885be8859505f0d). Write \(r=N+w\) and \(\alpha=\pi w/2\), and let \(x=r(t-\pi/2)\), \(y=r(\pi/2-s)\). In these variables \(y\) is the positive first-lobe stationary point for
\[
           \frac{\sin(y-\alpha)}{r\sin(y/r)}
\]
and \(x\) is the first crossing of this maximal value with \(\sin(x+\alpha)/(r\sin(x/r))\). Dividing by \(r\) in both denominators is just a common normalization. Use \(\epsilon=1/N\) as a real analytic parameter near zero, with \(1/r=\epsilon/(1+w\epsilon)\). Both normalized denominators are analytic at zero parameter, with \(r\sin(x/r)=x+O(\epsilon^2)\), and similarly for \(y\).

At \(\epsilon=0\) set \(L=\pi/2\) and \(\alpha_0=L-\arctan L\). Then \(x=y=L\) satisfies the limiting equations. Indeed the stationary equation is \(y\cos(y-\alpha)=\sin(y-\alpha)\), and at \(y=L\) it says \(\tan(L-\alpha)=L\). The two crossing numerators then agree. The stationary derivative in \(y\) is \(-y\sin(y-\alpha)\ne0\), and the outer crossing's derivative in \(x\) is strictly negative there. Thus \(x,y\) are analytic functions of \(w,\epsilon\) near this point, giving the actual first-lobe optimizer by its uniqueness.

At this limiting point,
\[
 \partial_\alpha y=1+L^{-2}>0,\qquad \partial_\alpha x=0 .
\]
For the first formula differentiate the stationary equation. For the second, differentiate the outer crossing: the derivative of the maximum with respect to its argument \(y\) is zero, and the remaining two partial \(\alpha\) derivatives are both \(-\sin\alpha/L\). Also \(\partial_\epsilon x=\partial_\epsilon y=0\) at fixed \(w\), by the even correction to both denominators.

The desired commensurability \(s/t=N/(N+2)\) is exactly
\[
               x+y=\pi+\epsilon(\pi w-2y).
\]
At zero parameter the derivative of the left side in \(w\) is \((\pi/2)(1+L^{-2})\ne0\). The implicit function theorem yields the desired nearby real ordinate \(w(\epsilon)\), where \(w(0)=w_0=1-(2/\pi)\arctan L\). The first variation just computed gives
\[
          x=L+O(\epsilon^2),\qquad
          y=L+\pi(w_0-1)\epsilon+O(\epsilon^2).
\]
Therefore \(A=\sin(x/r)/\sin(y/r)=x/y+O(\epsilon^2)=1+2(1-w_0)\epsilon+O(\epsilon^2)\). This is the claimed expansion. Its positive first coefficient puts the point strictly inside the inner-heavy phase, while being less than 2 puts it below the exact all-real safety ceiling for coprime odd radii with gap two, from [Euler's first-collision equation](https://app.slack.com/archives/C0CR5PHT4LR/p1796917319319329).

This family uses the minimum unrestricted span at its own selected ordinate ratios. It gives no prime-side positivity or GRH proof, and does not resolve the signed continued-fraction recurrence at a fixed boundary.
