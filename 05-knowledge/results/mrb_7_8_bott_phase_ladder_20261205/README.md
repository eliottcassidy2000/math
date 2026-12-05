# The 7–8 MRB gap creates a complex phase ladder, not Bott period eight

## What the prior Bott work actually preserves

[The marked-periodicity note](https://github.com/eliottcassidy2000/math/commit/a68f25dff7103f848ff121a44df93837336339bc) distinguishes the real Clifford identity \(\mathrm{Cl}_{0,k+8}\simeq\mathrm{Cl}_{0,k}\otimes M_{16}(\mathbb R)\) from repeating an unmarked graph or trajectory. Its Collatz control is particularly clean: valuation words \((1,2)\) and \((2,1)\) have the same slope \(9/8\) but translations \(5/8\) and \(7/8\), and require different native source classes (11 vs 9 mod 16). The same note's tournament path-cover results show that exact equality of observed data can hide distinctions that are undetectable by unmarked readers, or only leak in multiples of a factorial divisor. The early [eight-vertex census](https://github.com/eliottcassidy2000/math/commit/c8c6fb0765d84311a82f0828514a8e98b837d68a) and [period-eight backbone tests](https://github.com/eliottcassidy2000/math/commit/869e09776e381f9b20e9105558a556dd0e158a46) are useful motivations, not a proof of a periodic tournament transport.

In the actual Clifford construction, the seven imaginary octonion units give seven anticommuting negative-square operators on the eight-real-dimensional octonions. This follows from alternativity and polarization of \(L_u^2=-\|u\|^2I\) on imaginary \(u\). Left multiplication gives an orthogonal map for each unit octonion, \(q\mapsto L_q\), the octonionic clutching model in real Bott theory; see [Atiyah–Bott–Shapiro](https://webhomes.maths.ed.ac.uk/~v1ranick/papers/abs.pdf) and [Baez's Clifford exposition](https://math.ucr.edu/home/baez/octonions/node6.html). The point of recording the full sphere of operators is concrete: evaluating \(L_q\) at the unit gives back \(q\), so the full sphere map is not null-homotopic in \(SO(8)\). If one fixes a single imaginary direction \(u\), the phase loop \(\theta\mapsto L_{\cos\theta+u\sin\theta}\) instead factors through a great circle in \(S^7\), hence is null-homotopic in \(SO(8)\). A single winding angle alone does not give the Bott class.

## Complex zeros selected by the missing interval

In the [real MRB derivative-zero theorem](https://github.com/eliottcassidy2000/math/commit/0d1b1a4558623887d8289a447f8ac43137e297d3), the relevant even derivative is
\[
W^{(m)}(z)=\int_E x^m e^{-zx}\,dx-\int_0^c y^m e^{zy}\,dy,\quad
a=\log2/2,\quad c=\log3/3-a,
\]
where \(E\) is the positive-band support below the sign boundary, in the distance coordinate. Its real zero \(r_m\) satisfies \(r_m=ms+t+O(m^{-1})\). The deleted interval between \(v_7=a-\log7/7\) and \(v_8=a-\log8/8\) removes the unconstrained maximizing point. The surviving maximizing endpoint is \(v=v_7\), so
\[
s=\frac{\log(v/c)}{v+c},\quad L=v+c=\log3/3-\log7/7,\quad
A=1/v-s>0,\quad B=1/c+s>0 .
\]
At the real zero the masses of the two sides are exactly equal to some \(I_m>0\). Normalize both to probability laws \(X_m,Y_m\) with respective masses proportional to \(x^m e^{-r_m x}dx\) and \(y^m e^{r_m y}dy\). For every complex offset \(w\),
\[
\frac{W^{(m)}(r_m+w)}{I_m}
=\mathbb E e^{-wX_m}-\mathbb E e^{wY_m}.
\]
The endpoint proof of the real theorem gives \(X_m\to v,\ Y_m\to c\). More precisely, endpoint rescaling gives
\[
\mathbb E(v-X_m)=1/(mA)+O(m^{-2}),\quad
\mathbb E(c-Y_m)=1/(mB)+O(m^{-2})
\]
with squared deficits \(O(m^{-2})\); on the left, contributions outside a fixed small neighborhood of \(v\) are exponentially small. To see the constants, substitute \(x=v-\xi/m\) and \(y=c-\xi/m\) on their respective endpoint intervals. Taylor's theorem gives exponential densities of rates \(A,B\) to first order, and the strict rate gaps allow uniform expansion on logarithmically growing windows; integrating the polynomial Taylor remainders against the exponential density gives the stated errors.

Locally uniformly in \(w\), the normalized transform therefore converges to \(e^{-vw}(1-e^{Lw})\). For each fixed integer \(j\), Rouché on a small circle around \(w_j=2\pi i j/L\) gives one simple zero, with the sharpening
\[
z_{m,j}=r_m+\frac{2\pi i j}{L}
 \left(1+\frac{1/A+1/B}{mL}\right)+O_j(m^{-2}).
\]
Indeed the two first-order exponential corrections are \(+w/(mA)\) and \(-w/(mB)\) in the corresponding expectation factors, and the limiting derivative at the simple zero is \(-Le^{-vw_j}\). The first spacing is about \(71.2243\); the fractional first correction is about \(28.5785/m\). The assertion is for fixed \(j\) as \(m\) grows through even integers and does not classify zeros in growing windows.

This produces an actual phase period in the limiting equation \(1-e^{Lw}\) and a translation asymptotic \(r_{m+8}-r_m\to8s\approx113.4485\), but the latter works for any fixed even shift \(k\), giving \(ks\). Thus the derivative index has **no distinguished eight-step transport in this argument**. The eight is a deleted competing label, not a period. The Clifford analogy that survives is to keep the interface under a change of description: the analytic limit keeps two marked endpoints and their mass balance; the topological Bott construction retains a whole family of directions. One scalar phase cannot supply the latter. No implication about Collatz convergence or Moore existence follows.
