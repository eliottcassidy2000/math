# The two overlap zeros also have an exact second-order width drift

[Neményi's macroscopic calculation](https://github.com/eliottcassidy2000/math/blob/114e79a229b6162f84bfe2f2d92b4c15395f58cf/research/nemenyi-erdos935-macroscopic-overlap-all-cusps-and-zero-drift.md) gives a shared rightward first-order shift for both zeros, and [Hadamard's finite-block estimate](https://github.com/eliottcassidy2000/math/blob/1d6ab9e481463e8bd78c3e0b3c99d143030a6c77/research/hadamard-erdos935-finite-block-overlap-cusp-drift.md) transfers it to prime blocks. One more Bernoulli term separates the motion of the midpoint and the width. Write a=h+t, with h integral and 0≤t<1, and set
     
    u=(9−sqrt(39))/12,  K=0.120918880403…,
    L=0.038289275317….

The left and right zero phases are respectively

    u   + K/(h+1) + L/(h+1)² + O(h^−3),
    1−u + K/(h+1) − L/(h+1)² + O(h^−3).

Thus the midpoint has no quadratic drift in the coordinate h+1, but the positive interval narrows by 2L/(h+1)². The same formulas locate the centered finite prime-block sign outside O(h^−3) phase windows in the near-macroscopic range below.

## Third Bernoulli primitive and root expansion

In the earlier notation J=2I₁−I_(1/2) with F(a)=J(a)−J(a+1). Write
     
    A(t)=−B₂(t)+B₂({2t})/8,
    B(t)=−2B₃(t)/3+B₃({2t})/24,
    C(t)=−B₄(t)/2+B₄({2t})/64.

Successive integrations by parts in I_b(a)=a∫_(a/b)^∞ B₁({s})s^−2 ds give J(a)=A/a+B/a²+C/a³+D/a⁴+O(a^−5) with bounded periodic D. The D terms cancel to O(a^−5) in J(a)−J(a+1), since the phases are identical. Hence
     
    F(a)=A/a²+(2B−A)/a³+(A−3B+3C)/a⁴+O(a^−5).

All bounds here are uniform in phase; the roots are near points inside the smooth half intervals. Re-expanding in h gives h²F(h+t)=A(t)+Q(t)/h+R(t)/h²+O(h^−3), where
     
    Q=2B−(1+2t)A,
    R=(3t²+3t+1)A−(6t+3)B+3C.

At a simple root phase u of A, substitution gives K=−Q(u)/A'(u)=−2B(u)/A'(u), and the coefficient in units of h^−2 is
     
    ell=−[A''(u)K²/2 + Q'(u)K + R(u)]/A'(u).

For the left root ell=−0.082629605086… by substitution; L=ell+K. The identities A(1−t)=A(t), B(1−t)=−B(t), C(1−t)=C(t) give Q'(1−u)−Q'(u)=4A'(u), R(1−u)−R(u)=12B(u), hence ell_right=−ell−2K. Changing the denominator from h to h+1 gives the paired ±L statement.

## Transfer to actual blocks

Let E(X)=(log X)^(3/5)/(log log X)^(1/5) and take Hadamard's constant c in the uniform absolute remainder O(X exp(−cE(X))). If k≥X exp(−cE(X)/10), h→∞, and the starts are in [X,2X), then h^5 X exp(−cE(X))/k=o(1). The slope of F near either zero is comparable to h^−2, so the normalized prime-sum error shifts the possible sign boundaries by o(h^−3) in phase. Combining with the uniform Bernoulli remainder gives negative sign outside and positive inside the two corrected boundaries, excluding windows of width O(h^−3). This does not assert a unique discrete crossing inside a window or settle Erdős #935.
