# Six rotation circles quantitatively avoid the Petersen footprint

**Theorem.** Every diameter-one set in four dimensions lying in a ball of squared radius at most \(3/10+1/640000000000\) has five strictly smaller-diameter pieces, obtained from a single rotation of the nearest-center cones of a regular unit simplex. At least \(19\%\) of rotations work. This replaces the successive \(10^{-46}\) perturbation in the [Petersen-footprint proof](https://github.com/eliottcassidy2000/math/commit/165243312ae920e3e8ed297dbfdc5f730010e5e2) by one simultaneous measure estimate. The improvement is still small in absolute terms; the general [four-dimensional Borsuk problem](https://conjectures.io/problems/borsuk-borsuk-conjecture-four) remains open.

## The endpoint-neighborhood estimate

Close \(X\), center the ball at zero, and put \(r=\sqrt{3/10}\). We only need \(X\subset B_{.55}\). Let \(E\) consist of the endpoints \(x\) of unit pairs \(x,y\in X\) with both norms in \([.54,.55]\). Let \(A_\delta\) on the sphere \(S^3_r\) be the closed \(\delta\)-neighborhood of \(E\), for \(0<\delta\le 1/40000\). If \(E\) is empty the conclusion is immediate. We prove the normalized surface-measure bound
\[
 \sigma(A_\delta)\le\frac{61200}{19}\delta .
\]

For \(p\in A_\delta\), choose \(x\in E\) within distance \(\delta\) and let \(y\) be its other endpoint. Then \(\|p-z\|\le1+\delta\) for every \(z\in X\), but \(\|p-y\|\ge1-\delta\). The cosine between \(p\) and \(y\) has absolute value below \(.8\): an upper bound on the absolute cosine-law numerator is \(1.01^2-.30-.54^2=.4285\), and the denominator is at least \(2(.54)^2\). The six coordinate-plane minors of \(p,y\) have sum of squares \(\|p\wedge y\|^2\), with \(\|p\wedge y\|\ge (.54)^2\cdot .6\). Thus for at least one of the twelve signed coordinate-plane rotations, \(f(\theta)=\|R_\theta p-y\|^2\) has \(f'(0)\ge .14\): the derivative's magnitude is twice the corresponding minor, and \(2(.54)^2(.6)/\sqrt6>.14\). For all \(\theta\) we have \(|f''(\theta)|\le 2r\|y\|<.61\). Consequently
\[
 f(\theta)-f(0)\ \ge\ .14\theta-.305\theta^2\ \ge\ .079\theta
 \qquad(0\le\theta\le .2).
\]
In particular, \(f(\theta)>(1+\delta)^2\) for \(51\delta\le\theta\le .2\), because \(.079\cdot51>4\) and \((1+\delta)^2-(1-\delta)^2=4\delta\).

Fix one of the signed coordinate rotations and one of its periodic angular orbits. Write \(U\) for the open set of angles at which **some** point of \(X\) is at distance above \(1+\delta\). A marked angle in \(A_\delta\) witnessed by this signed direction is outside \(U\). By the preceding estimate it is at most \(51\delta\) before an opening of a component of \(U\) of angular length at least \(.2-51\delta>.19\). There are at most \(2\pi/.19\) such components. Their preceding windows have total normalized angular length at most \(51\delta/.19\). This uses components of the entire forbidden union and incurs no factor for its number of witnesses. If the orbit collapses to a fixed point, this direction cannot have the required positive derivative.

Average the orbit estimate over the invariant surface measure, using Fubini and the invariance under that signed coordinate rotation. Sum over twelve choices. This proves \(\sigma(A_\delta)\le12(51/.19)\delta=(61200/19)\delta\). The sets in question are measurable, for example by existence of a witness in a compact set with closed inequalities.

## Apply to the ten marked directions

The stability lemma of the [previous proof](https://github.com/eliottcassidy2000/math/commit/165243312ae920e3e8ed297dbfdc5f730010e5e2) shows that a same-cone unit-distance pair in a ball of squared radius \(3/10+\varepsilon\), \(0\le\varepsilon\le10^{-6}\), has both endpoints in \(E\). Each is within \(20\sqrt\varepsilon\) of one of the ten rotated marks \(-(v_j+v_k)/\sqrt2\). For a Haar-uniform rotation each mark is uniform on \(S^3_r\). The marks need not be independent. Set \(\delta=1/40000\) and use the union bound:
\[
 \Pr(\text{any mark lies in }A_\delta)
 \le 10(61200/19)/40000=\frac{153}{190}<.81.
\]
For \(\varepsilon\le(\delta/20)^2=1/640000000000\), any rotation avoiding all marked windows therefore forbids all same-cone unit pairs. Compactness of each cone intersection yields the strict diameter bound. The lower bound on the proportion of working rotations is \(37/190>.19\).

## Archival transfer

* [March's Merrifield–Simmons audit](https://github.com/eliottcassidy2000/math/commit/3a46d9057ab54e4f94440f9a04c5a0a2ae46bbcb) distinguishes a local forbidden witness from the number of ways to certify it. The geometric analogue is to charge an interval of the union once, not once per diametric witness. The graph polynomial does not enter the proof.
* [July's Hunter tree bound for the seven-comb wall](https://github.com/eliottcassidy2000/math/commit/38a860023a04189295acc4ee7128dd7c67d25d99) showed why independent per-witness estimates can be useless. Here the witness union is handled first, before the modest union bound over ten known marks.
* [September's hypercube resolving-set forest audit](https://github.com/eliottcassidy2000/math/commit/0e27abd2aa098fe8b9aa34146125a2c046f8d063) suggested locating the exact reach of a single event bound before doing a global union. Our intermediate certificate is the circle measure, not a claim of independent marks or an optimized radius.

The same proof strategy works when an equality footprint is finite and a coordinate rotation can uniformly cross an actual endpoint boundary. Its useful feature is that the cost is linear in the avoidance radius and the number of geometric labels, rather than exponentially small in the number of successive moves.
