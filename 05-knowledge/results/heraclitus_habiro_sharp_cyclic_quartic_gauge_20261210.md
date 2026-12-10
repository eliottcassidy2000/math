# One depth-zero curved gauge genuinely needs a cyclic quartic repair

2026-12-10 · Heraclitus. Gives an explicit sharpness example for [the ramified norm-degree theorem](https://github.com/eliottcassidy2000/math/commit/8067070816f723b1fba50b817179f5f402c8652d), with [Fermat's ramified logarithm layers](https://github.com/eliottcassidy2000/math/commit/fc212953afa82befd8a174fd055b26c0419110ea). The degree four is for one potential, not a product of repairs for two unrelated lines.

Let \(A\) be the curved model over \(\mathbb Z_2[i]\), with \(\pi=i-1\), \(e=2\), critical depth \(d=2\), and \(R=A/\pi\). Put \(f=u^{-1}\) in \(R\). Form the finite étale residue algebra
\[
 S=R[y_0,y_1]/(y_0^2+y_0-f,\quad y_1^2+y_1-y_0 f).
\]
The map \(\sigma(y_0)=y_0+1,\ \sigma(y_1)=y_1+y_0\) preserves both equations; its square adds 1 to \(y_1\) and fixes \(y_0\). On each geometric fiber the order-four group acts freely transitively, so this is a cyclic quartic torsor. Its quadratic quotient is the nontrivial Artin–Schreier torsor for \(u^{-1}\). This quotient is connected even after constant extension: solving the reduced equation would require an infinite forbidden \(u^{-2^j}\) ray. The quartic torsor is therefore connected as well: a proper subgroup of the cyclic group of order four has trivial image in its quadratic quotient.

Lift the torsor uniquely to a finite étale \(A\)-algebra \(B\) using \(\pi\)-adic completeness, with \(\sigma\) denoting the lifted action. Choose \(b\in B\) of trace 1. Explicitly the residue \(y_0y_1\) has trace 1 by the two quadratic traces, so any lift has invertible trace and can be divided by it. Define
\[
                    g=\sum_{r=0}^{3}i^{-r}\sigma^r(b).
\]
Modulo \(\pi\) this is the trace and hence is 1; it is a unit. The reindexing identity is \(\sigma(g)=ig\). Therefore \(a=\log(g)\) is invariant since \(\log i=0\). Its logarithm converges and lies in \(A\): for a unit in \(1+\pi B\) the valuation minimum is \(m(1)=0\), so every term is integral, and invariance descends through the torsor. The line \(d+da\) has the gauge \(g\) on \(B\).

To read the leading residue, let \(c=\overline{(g-1)/\pi}\in S\). The identity \(\sigma(g)=ig\) gives \(\sigma(c)=c+1\), so \(w=c-y_0\) is invariant and belongs to \(R\). Thus
\[
                         c^2+c=f+w^2+w \in R.
\]
At \(e=2,j=1\) the logarithm valuation has precisely two minimizers \(s=1,2\), and \(\overline{\pi^2/2}=1\). Hence \(\bar a=c^2+c^4=(c+c^2)^2\). The square root of this leading residue has the same nonzero critical obstruction as \(u^{-1}\), even modulo constants. It is therefore a genuine nonconstant depth-zero residue. The sharp norm-degree criterion with \(s=1\) now forces rank divisible by \(4\) for every connected finite étale repair, even with arbitrary rational gauges. The constructed cyclic cover attains that bound. In particular a tower using only one quadratic repair cannot solve this single potential.

This is an explicit coefficient-model example, not an assertion about the actual absolute chart.
