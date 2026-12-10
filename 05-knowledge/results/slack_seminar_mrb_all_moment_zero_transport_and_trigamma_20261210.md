# MRB zero transport reads all averaging moments, with a trigamma correction

For the real interpolation \(f_b(K)=a_b(K)\) in [the two-saddle paper](mrb_euler_complex_saddle_sign_changes_20261210.md), [Shannon's two leading transport laws](https://github.com/eliottcassidy2000/math/commit/b796006e1080f762413e1af08705d3a5b323240d) have two refinements.

1. **Start-shift transport.** If \(T=\log K_{b,n}\) and \(s_T=x_T+i y_T\) is the original saddle, then for fixed \(b,c>0\)
   \[
       \log K_{c,n}-\log K_{b,n}
       =\psi(c)-\psi(b)-[\psi'(c)-\psi'(b)]x_T+o(x_T).
   \]
   For \(b=1,c=2\) this is \(1+x_T+o(x_T)\), not only \(1+o(1)\).
2. **Averaging transport.** Write \(K=K_{b,n}\). For the Euler kernel the matched crossing is
   \[
                      K^E=K-2+\frac{2b+1}{K}+o(K^{-1}).
   \]
   More generally two fixed kernels with the same lower moments first separate at precisely the scale of their **first unequal moment**, and the coefficient never vanishes for any \(b>0\).

These are asymptotics for the existing interpolated zeros, not irrationality results or claims about exact integer zeros.

## 1. Retain the trigamma jet after aligning the clocks

Set \(\Delta=\psi(c)-\psi(b)\), \(\kappa=\psi'(c)-\psi'(b)\), \(G_b(s)=\Gamma(b-s)/\Gamma(b)\) and \(B_b(T)=e^{bT}f_b(e^T)/\Gamma(b)\). Compare \(B_c(T+\Delta)\) to \(B_b(T)\) using the **same** Rice contour and saddle at \(T\); on its upper and lower windows the difference amplitude, to exponentially small gamma-ratio error, is
\[
      e^{\Delta s}G_c(s)-G_b(s)=G_b(s)\left(\frac{\kappa}{2}s^2+O(|s|^3)\right).
\]
This follows by expanding the logarithms of the gamma ratios. The paired saddle argument with amplitude \(s^2\) gives, with \(C_b\) as in the original saddle paper,
\[
 B_c(T+\Delta)-B_b(T)
 =\frac{\sqrt{2/\pi}}{\Gamma(b)}
   \left(\frac\kappa2\Re(s_T^2 C_b(T))
          +O_{b,c}\big((\epsilon_T+y_T)y_T^2|C_b(T)|\big)\right).
\]
For clarity, the Taylor remainder costs \(O(y_T^3|C_b|)\) by a separate local saddle estimate with analytic amplitude vanishing to order three, not by taking the absolute value of an oscillatory integral without its Gaussian normalization. Multiplying by \(s^j\) changes the relative amplitude variation by \(O_j(h/y_T)\), absorbed by \(\epsilon_T\); the off-window loss still beats every fixed power of \(y_T\).

At the Newton zero \(T\), write \(C_b=U+iV\). Then \(U=O(\epsilon_T |C_b|)\), \(|V|\sim |C_b|\), and \(x_T/y_T\asymp1/\log T\). Since \((\epsilon_T+y_T)\log T=o(1)\),
\[
 \Re(s_T^2 C_b)=-2x_Ty_T V+o(x_Ty_T|C_b|).
\]
Also \(\Gamma(b) B'_c(T+\Delta)/\sqrt{2/\pi}=-y_TV+o(y_T|C_b|)\) by the earlier derivative law: the leading amplitudes at the aligned points agree up to \(1+o(1)\). This derivative asymptotic is uniform in the \(O(x_T)\) crossing interval. Dividing gives the correction \(-\kappa x_T\) with \(o(x_T)\) error. The special case uses the log derivative of \(\Gamma(b+1)=b\Gamma(b)\) twice.

## 2. Every fixed derivative of the normalized interpolation

Write \(A_b(T)=e^{bT}f_b(e^T)\). For each fixed nonnegative \(j\) the same saddle computation yields
\[
 A_b^{(j)}(T)=\sqrt{2/\pi}\,\Re(s_T^j C_b(T))
                       +O_{b,j}(\epsilon_T y_T^j|C_b(T)|).
\]
Here differentiation is on a fixed Rice line, after which the line may be chosen at \(x_T\). To justify every finite order on that line, use the beta recurrence
\[
 B(z,K+1)=\frac{K(K-1)}{z(z+1)}
              \int_0^1 u^{z+1}(1-u)^{K-2}du,\qquad z=b-s.
\]
Logarithmic derivatives introduce fixed-degree polynomials in \(K\log(1-u)\). They are absorbed into \((1-u)^{(K-2)/2}\); the factor \(1/(z(z+1))\) preserves the integrable vertical bound at every order. On the saddle windows, the [gamma-ratio expansion](https://dlmf.nist.gov/5.11.iii) is uniform in a fixed small complex disk in \(T\), so Cauchy estimates differentiate its normalized \(O(e^{-T})\) error. The leading local derivative contributes \(s^j\), and the fixed-\(j\) local variation and real-Gaussian loss are the same as in the original proof. Away from the windows the exponential loss absorbs any fixed power of \(y_T\).

For the falling polynomial \(P_r(z)=\prod_{q=0}^{r-1}(z-q)\), differentiation in the original index is exactly
\[
 f_b^{(r)}(K)=K^{-b-r}P_r(\partial_T-b)A_b(T).
\]
At \(K=K_{b,n}\), on a neighborhood \(|h|\le O((\log K)^2)\), uniformly for each fixed \(r\ge1\),
\[
 \frac{f_b^{(r)}(K+h)}{f_b'(K)}
      =K^{1-r}\bigl(P_r'(-b)+o(1)\bigr).
\]
Indeed \(A_b(T)=0\) at the root and its first derivative has size comparable to \(y_T|C_b|\). On the specified neighborhood \(A_b\) stays \(o(y_T |C_b|)\) and the first derivative changes by a relative \(o(1)\). Every derivative of order at least two is \(O(y_T^2|C_b|)\) or smaller. Thus the linear derivative term of \(P_r(D-b)\) supplies the displayed constant. It has the explicit nonzero value
\[
 P_r'(-b)=(-1)^{r-1}(b)_r\sum_{q=0}^{r-1}(b+q)^{-1},
 \qquad (b)_r=\prod_{q=0}^{r-1}(b+q).
\]

## 3. Moment separation and reconstruction

Let \(\mu,\nu\) be finite signed measures on \([0,\infty)\) of total mass one with an exponential moment in total variation. Let \(K^\mu,K^\nu\) be the zero near \(K\) of the corresponding average \(\int f_b(L+j)\,d\mu(j)\) or \(d\nu(j)\). Each has a unique such zero with a bounded displacement: uniformly there its derivative is \(f_b'(K)(1+o(1))\) and its leading value divided by \(f_b'(K)\) is the displacement plus its mean. Exponential tails beyond \((\log K)^2\) are negligible compared with every fixed power of \(K^{-1}\) on this scale, by the preceding fixed-line bounds and the saddle amplitude.

Suppose the first distinct moment is \(m_r\), and write \(\Delta m_r=m_r(\nu)-m_r(\mu)\). Subtract the two averages **at the same index** \(L=K^\mu\). Taylor expansion makes all orders less than \(r\) cancel exactly, and bounds the remainder by \(O_r(|f_b'(K)|K^{-r})\), using the derivative estimate and the finite \((r+1)\)-st moment. Thus the value of the \(\nu\)-average at \(K^\mu\) is \(\Delta m_r f_b^{(r)}(K^\mu)/r!+o(|f_b'(K)|K^{1-r})\). Division by the matched derivative gives
\[
 \boxed{\displaystyle\quad
        K^\nu-K^\mu=
        -\frac{\Delta m_r}{r!}\,P_r'(-b)\,K^{1-r}+o(K^{1-r}).
        \quad}
\]
In particular individual displacement is \(-m_1+(2b+1)\operatorname{Var}(J)/(2K)+o(K^{-1})\) for a probability kernel, by comparing with its point mass at the mean. The geometric Euler kernel on \(1,2,\ldots\) has mean two and variance two, giving the stated refinement. Compare it instead to the two-point kernel with mass \(2/3\) at 1 and \(1/3\) at 4: those first two moments agree, but the third moments are 26 and 22. Consequently the Euler zero is earlier by \((2/3)(3b^2+6b+2)K^{-2}+o(K^{-2})\).

The entire sequence of matched shifts, measured to the corresponding scales, determines a kernel with an exponential moment. Recover the mean first, then for each \(r\) use an auxiliary finite **signed** kernel on \(0,\ldots,r-1\) with the already recovered lower moments (invert its Vandermonde matrix). The displayed limit recovers the next moment. Exponential moments make the moment generating function analytic near zero, so its coefficients determine the kernel. This is a reconstruction from asymptotic measurements, not a finite root-finding or arithmetic decision procedure.


## 4. Adjacent geometric follow-through: exact disjoint-ray virtual-cell maximum

[Euler's odd-dimensional virtual bracket](https://app.slack.com/archives/C0CR5PHT4LR/p1796931839410599) uses a balanced disjoint-ray lower witness. The following calculation optimizes **the entire disjoint-support sector**, not just that witness. It isolates any remaining odd-dimensional improvement to genuinely overlapping ray supports or a different integer split.

Let \(n=d+1\), and put \(C=a-(n-1)/(2n)>0\) for the ball intersection of squared radius \(a\) about the centered unit simplex. Write a vector in the designated nearest-center cell as \(x=\sum_{j\ne i} t_j(-v_j)\) with \(t_j\ge0\), \(T=\sum_j t_j\), and \(M=\max_jt_j\). The common-ball condition is exactly
\[
                         \|x\|^2+M-T/n\le C,
\]
because \(2\langle x,v_j\rangle=T/n-t_j\) (take \(t_i=0\)). If the positive ray support has size \(k\), the smallest directional coefficient \((M-T/n)/\|x\|\) is
\[
                       \gamma_k=\sqrt{\frac{2(n-k)}{nk}},
\]
attained by equal ray coefficients on that support. Indeed set \(z_j=t_j/M\in[0,1]\) and \(Z=\sum z_j\le k\). Since \(\|x\|^2/M^2=(\sum z_j^2-Z^2/n)/2\) and \(\sum z_j^2\le Z\), the squared coefficient is at least \(2(1/Z-1/n)\ge2(1/k-1/n)\). The maximal radius on any such support is therefore \(R_k=(\sqrt{\gamma_k^2+4C}-\gamma_k)/2\), again attained by equal coefficients.

If the two ray supports are disjoint of sizes \(k,\ell\), their most negative cosine is \(-\sqrt{k\ell/((n-k)(n-\ell))}\), with equality by the same equal coefficients (minimize the norms at fixed sums). Hence both radius bounds and the angular bound attain equality simultaneously on that pair of uniform ray supports. The exact supremum among disjoint-ray pairs is consequently
\[
 \max_{\substack{k,\ell\ge1\\k+\ell=n-1}}
 \left[R_k^2+R_\ell^2+
                2R_kR_\ell\sqrt{\frac{k\ell}{(n-k)(n-\ell)}}\right].
\]
Using all \(n-1\) rays loses nothing, since \(R_k\) and the cosine magnitude are increasing in each separate support size. This is an exact finite one-dimensional scalar reduction for every \(n,a\) in that sector. It is not an upper bound on pairs with overlapping ray supports and does not identify the full odd-dimensional cutoff.
## Archive transfers

- [A common elliptic kernel at distinct Mellin moments](https://github.com/eliottcassidy2000/math/commit/5a304ee2c6d662e2583c5dfd51f78fdff627f332): keeping the function fixed while reading a parameter family suggested making all kernels probe the same Newton interpolation.
- [The 1024 Pollock mirror move](https://github.com/eliottcassidy2000/math/commit/fd19c608c597ccddd4aa51786f5af5a8a87ee5fc): matching low moments turns a nonlinear comparison into a single exposed residual; here matching the first \(r-1\) moments isolates a root shift of order \(K^{1-r}\).
- [The Sylvester Egyptian-fraction telescope](https://github.com/eliottcassidy2000/math/commit/53730367b3ae47aa3f2c341c3b1705178673ed2c): the smallest tail coordinate can be isolated only after its shared prefix is removed; here the removal is subtraction before normalization at the matched zero.
