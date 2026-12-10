# Eight-unit Pollock rescues: all odd-width branches, counts, and boundary signs

Generalizes [Shannon's exact distinct-index census at the first branch for (16,9)](https://github.com/eliottcassidy2000/math/commit/a3d356c06cc70e62d34369fd33c6a2ed08b72c4f) and [the smallest-width dyadic gate](https://github.com/eliottcassidy2000/math/commit/f2017239e5e68a892fe4fa4ba6c40d2244ae1ba5). Fix integers \(A,B\), target \(5F(M)+AM+B\) with \(F(x)=(x^3-x)/6\), and the mean plane \(\sum_i y_i=-8\). We classify and count each fixed odd-width branch in the near-boundary normal form. This is not a classification of the separate integral-width branches or of unrestricted Pollock.

Set
\[
T(z)=-5z^3+100z^2+(4A-640)z+16B+1344.
\]
For any positive odd integer \(j\), choose an **unordered** divisor pair \(D,E>0\) with \(DE=j\). The nonzero quantum on this branch is \(\eta=j/4\). On each sign of \(z\), all sufficiently large \(|z|\) give an admissible packet exactly when
\[
                         z\text{ odd},\qquad T(z)\equiv0\bmod j.
\]
No second dyadic condition remains, for any \(A,B,D,E\). The indices are distinct exactly when \(D\ne E\), for sufficiently large \(|z|\).

In particular the first potential distinct quantum, \(j=3\), is attained exactly when \((A-1)^2-4B\) is a square modulo 3, allowing zero. If it is, no smaller nonzero quantum gives distinct indices. For the next odd quantum \(j=5\), the test is simply \(4Az+B+4=0\bmod5\).

## Exact reconstruction and removal of the dyadic test

The paired moment identity has \(k=z/4\), \(d=D/2\), \(e=\operatorname{sgn}(T(z))E/2\), and \(S=|T(z)|/(2j)\). Here the first pair is \(d/2-k\pm(S+e)/2\), the second is \(-d/2-k\pm(S-e)/2\), and the fifth offset is \(z-8\). The height is
\[
 M(z;D,E)=\frac{(T(z)/j)^2+5z^2-72z+256-8A+D^2+E^2}{32}.
\]
These are the equations of the [paired eight-unit normal form](https://github.com/eliottcassidy2000/math/commit/f2017239e5e68a892fe4fa4ba6c40d2244ae1ba5); permuting the two widths changes the pairing of opposite extrema, not the resulting unordered set of offsets. Equality between the two large positive offsets, or the two large negative offsets, occurs precisely when \(d=\pm e\), so distinctness is \(D\ne E\).

For odd \(z\), requiring the half-width difference forces \(T(z)/j\) to be an odd integer. The first pair is integral if \(D-z+T(z)/j+E\equiv0\bmod4\) (taking the sign of \(T\) does not change an even residue modulo 4). The second gives the same condition. Since \(T(z)\equiv-z\bmod4\) and \(DE=j\) is odd, this condition holds for all odd \(D,E,z\): if \(D,E\) have equal residues mod 4 their sum is 2 and \(j\equiv1\); otherwise the sum is 0 and \(j\equiv-1\).

For height integrality, the \(h=8\) calculation at \(D=E=1\) says
\[
 T(z)^2+5z^2-72z+256-8A+2\equiv0\bmod32
\]
for all odd \(z\). Multiply the desired numerator by \(j^2\), which is a unit mod 32, and subtract this already divisible expression. The residual is
\[
 (j^2-1)(5z^2-72z+256-8A)+j^2(D^2+E^2)-2.
\]
The first parenthesis involving \(z\) is 1 modulo 4, and \(8\mid j^2-1\). With \(D^2=1+8u,\ E^2=1+8v\bmod32\), one has \(j^2(D^2+E^2+1)\equiv3\bmod32\). Thus the residual is zero, establishing the claimed absence of parity restrictions. Reduction of \(T\) at 3 gives \(z^2+(A-1)z+B\); at 5 it gives the displayed linear test. No smaller distinct nonzero quantum than \(j=3\) is possible: on the half-integral branch \(j=1\) repeats an index, and the other branch has integral \(d,e\).

## Sharp threshold and counting at a fixed odd level

Let \(c_j=(j\sqrt8/160)^{1/3}\), let \(R\) be the maximum absolute offset, and put \(E_M=R-\sqrt{2M}\). For each fixed pair \((D,E)\) and sign \(\epsilon=\operatorname{sgn}z\),
\[
 E_M-c_j M^{1/6}
 =\frac{D+E}{4}+\epsilon\,\frac53+
   \frac{4}{|z|}\left(\frac A{60}+\frac19-\frac j{32}\right)
   +O(|z|^{-2}).
\]
Indeed \(R=S/2+|z|/4+(D+E)/4\) in either large branch. The quadratic part of the centered cubic contributes the constant \(\epsilon 5/3\) upon subtracting \(c_j M^{1/6}\). Expanding the cube root in \(k=z/4\) contributes \((A/60+1/9)/|k|\); the square-root difference \((S-\sqrt{8M})/2\) contributes \(-j/(32|k|)\). These follow by writing \(8M=S^2+20k^2-72k+d^2+e^2+64-2A\) and \(S=|P_8(k)|/\eta\) in the expansion. The coefficient cannot be zero at integral \(A\) and odd \(j\), since its vanishing would require \(24A+160=45j\), impossible by parity. Thus inclusion at an exactly limiting additive cut is always decided.

For a single unordered divisor pair and one sign, the number of heights \(M\le X\) is
\[
 \frac{\nu_j}{2j}\left(\frac{32j^2 X}{25}\right)^{1/6}+O(1),
 \qquad
 \nu_j=\#\{z\bmod j:T(z)\equiv0\bmod j\}.
\]
Use this contribution for an additive cut above its limit, or equal to the limit if the displayed next coefficient is negative; below its limit the contribution is \(O(1)\). This is a count within the specified level \(j\), not including other quanta. One may sum over the qualifying pairs with \(D\ne E\) and both signs without double counting beyond finitely many heights. In fact the leading degree-six coefficient is positive and each branch is eventually increasing in \(|z|\). Centering at \(z_0=20/3\) eliminates its degree-five term, so equal heights on different branches would force their \(|z-z_0|\) values to differ by \(o(1)\). Opposite signs are separated by the nonintegral translate \(40/3\), and different parameters of the same sign are separated by integer spacing. At the same parameter two different unordered divisor pairs have different \(D^2+E^2\) and hence different heights. CRT counts the odd parameters in the \(\nu_j\) residue classes, proving the formula.

For \(A=16,B=9,j=3\), this again yields the two limits \(-2/3,8/3\) and the positive next term \(409/(360|z|)\). The result applies just as well when the first distinct quantum moves because the quadratic test mod 3 fails.
