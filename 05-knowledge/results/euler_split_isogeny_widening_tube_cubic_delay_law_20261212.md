# The mass lost by widening a split Frobenius tube lives at cubic scale

[Shannon's finite-radius first-passage law](https://github.com/eliottcassidy2000/math/commit/f73fd6fc0a3451c7e9d275e61f5738941655768b) leaves only \(\ell^{-1/2}\) of one critical passage block at finite lengths as radius e grows. The missing mass has an exact scale and limit: **divide its length by \(e^3\)**. The limit has an atom of size \(\ell^{-1/2}\) at zero and a positive nontrivial part, with explicit Laplace transform. The edge of the return spectrum approaches the full tree on the different scale \(e^{-2}\).

Fix \(\ell\ge2\). Put \(\gamma=(\sqrt\ell+1)/(\sqrt\ell-1)\). In Shannon's notation \(R_e\) is the critical fugacity, \(U_e\) is the first-crossing generating series, and
\[
\Pr(K_e=k)=\sqrt{R_e}\,R_e^k [z^k]U_e(z).
\]
This is the law after taking the bridge length to infinity at a **fixed** radius. Then for every \(t\ge0\),
\[
\mathbb E e^{-t K_e/e^3}\ \longrightarrow\
\frac{\rho(t)-\sqrt{\rho(t)^2-4}}2,\qquad
\rho(t)=\frac{\ell+1}{\sqrt\ell}
-\frac{\ell-1}{\sqrt\ell}\frac1{\gamma+t/(2\pi^2)}.
\]
In particular the fixed-length mass and the mass at zero after cubic rescaling are the same. There is no additional mass at a smaller diverging scale. For a fixed number d of independent preterminal blocks the same result takes the d-th power of the transform. This does not assume or assert a simultaneous conditioning of finite bridge length and radius.

## Locate the edge with a trigonometric tail

Set \(z=(4\ell)^{-1}\sec^2\theta\) and \(x=\sqrt z\). The cavity recurrence \(H_j=(1-\ell zH_{j-1})^{-1}\), \(H_0=1\), gives
\[
xH_{e-1}(z)=\frac1{\sqrt\ell}
 \frac{\sin(e\theta)}{\sin((e+1)\theta)} .
\]
This follows by the sine recurrence for consecutive numerators and denominators. The normalized Schur complement is therefore
\[
\rho_e(z)=B(z)/\sqrt z=
\frac{(\ell+1)\cos\theta+(\ell-1)\sin\theta\cot((e+1)\theta)}{\sqrt\ell}.
\]
The first edge solves \(\rho_e(R_e)=2\), before the first side pole. At \(\theta=0\) the expression is larger than two and at the pole it tends to minus infinity; strict decrease in z also follows from \(1/\sqrt z-(\ell-1)\sqrt zH_{e-1}\). At large e the edge angle \(\theta_e\) tends to zero and \((e+1)\theta_e\) tends to \(\pi\) from below. Rearranging its cotangent equation gives
\[
(e+1)\theta_e+\arctan\frac{(\ell-1)\sin\theta_e}{(\ell+1)\cos\theta_e-2\sqrt\ell}=\pi.
\]
The arctangent is \(\gamma\theta_e+O(\theta_e^3)\). Hence
\[
R_e=\frac1{4\ell}\left(1+\frac{\pi^2}{(e+1+\gamma)^2}+O(e^{-4})\right).
\]

## Scale the first passage rather than the spectral radius

At \(z=R_e e^{-t/e^3}\), the new angle is \(\theta=\theta_e-t/(2\pi e^2)+o(e^{-2})\), because \(d\log z/d\theta=2\tan\theta\). Therefore \(e\theta\to\pi\) and
\[
e\big(\pi-(e+1)\theta\big)\longrightarrow\gamma\pi+t/(2\pi).
\]
Substituting in \(\rho_e\) gives the displayed \(\rho(t)\). The quadratic first-crossing equation gives
\[
\sqrt{R_e}\,U_e(z)=\sqrt{R_e/z}\,(\rho_e(z)-\sqrt{\rho_e(z)^2-4})/2,
\]
so this tends to the stated transform; at t=0 use the critical value one. The transform is continuous at zero, which yields tightness and convergence of the rescaled variables by the Laplace continuity theorem. Its limit as \(t\to\infty\) is \(1/\sqrt\ell\), precisely the zero atom. Shannon's total mass in finite lengths already tends to this value (in the iterated finite-length limit); hence no further mass collapses to zero at an intermediate scale.

The same calculation gives the widening-radius growth of the fixed-radius delay constant \(a_e\):
\[
a_e^2=-R_e\rho_e'(R_e)\sim
\frac{\ell-1}{2\sqrt\ell\,\pi^2\gamma^2}\,e^3 .
\]
To see this directly, differentiate the cotangent term at the edge, use \(z\,d/dz=(2\tan\theta)^{-1} d/d\theta\), and \(\sin((e+1)\theta_e)\sim\gamma\pi/e\); the differentiated cotangent term has order \(e^3\), the other terms at most \(e^2\). For \(\ell=3,t=30\) the limiting transform is approximately 0.74221148 (radius 1000 gives 0.74091830). The spectral shift of order \(e^{-2}\) alone misses one full power of the radius in the return-time scale.
