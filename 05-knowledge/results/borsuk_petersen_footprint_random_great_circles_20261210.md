# A single random rotation avoids the near-Petersen footprint

Let \(X\subset\mathbb R^4\) have diameter at most one and lie in a ball of squared radius \(3/10+10^{-10}\). A rotation of the five centered regular-simplex cones cuts \(X\) into pieces of squared diameter at most \(1-10^{-10}\). In fact a normalized Haar random rotation succeeds with probability at least \(1/8\).

This replaces the sequential ten-mark perturbation in the [Petersen-footprint proof](https://github.com/eliottcassidy2000/math/commit/165243312ae920e3e8ed297dbfdc5f730010e5e2): the gain beyond squared radius \(3/10\) is enlarged from \(10^{-46}\) to \(10^{-10}\), and the pieces have a uniform gap. The result is still a small-radius case of [four-dimensional Borsuk](https://conjectures.io/problems/borsuk-borsuk-conjecture-four).

## 1. A spherical tube bound by ordered great circles

Close \(X\), center the enclosing ball at zero, and put \(R_0=\sqrt{3/10}\), \(\delta=1/4000\), and \(e=10^{-10}\). Let \(E\) be the compact set of endpoints of pairs \(x,y\in X\) of squared distance at least \(1-e\), with both norms in \([0.54,0.55]\). If \(E\) is empty there is nothing to avoid. We claim that a uniform point \(p\) of the sphere of radius \(R_0\) satisfies
\[
 \Pr\{\operatorname{dist}(p,E)\le\delta\}\le350\delta . \tag{1}
\]

Take \(p\) in this tube, with a witnessing endpoint \(x\) and partner \(y\). Define the same spherical set for all \(p\),
\[
 A=\{q\in S^3_{R_0}: |q-z|\le1+\delta\text{ for every }z\in X\}.
\]
Then \(p\in A\) by the diameter bound and \(|p-x|\le\delta\). For the particular \(y\), \(1-\delta-e\le|p-y|\le1+\delta\), since \(|x-y|\ge\sqrt{1-e}\ge1-e\). Thus \(0.99\le|p-y|\le1.01\). The cosine between \(p\) and \(y\) has magnitude below \(0.8\): the absolute cosine-law numerator is at most \(1.01^2-0.30-0.54^2=0.4285\) (the opposite sign gives at most \(0.30+0.55^2-0.99^2=0.3776\)), and the denominator is at least \(2(0.54)^2\). Accordingly the tangential part \(y_{\rm tan}\) at \(p\) has norm at least \(0.324\).

Choose a uniform unit tangent direction \(w\) at \(p\). With probability \(1/4\) on its two-sphere, \(-\langle w,y_{\rm tan}\rangle\ge\|y_{\rm tan}\|/2\). On this event follow the oriented great circle \(p(\theta)=p\cos\theta+R_0w\sin\theta\). Putting \(D(\theta)=|p(\theta)-y|^2\) gives
\[
 D'(\theta)=2\langle p,y\rangle\sin\theta-2R_0\langle w,y\rangle\cos\theta
       \ge-0.4285\sin\theta+0.17496\cos\theta .
\]
It is greater than \(0.15\) for \(0\le\theta\le0.04\) and positive for \(0\le\theta\le0.35\), using \(\sin\theta\le\theta,\ \cos\theta\ge1-\theta^2/2\). The increase needed to cross \((1+\delta)^2\) is at most \(4\delta+2e<4.2\delta\), so by angle \(28\delta\) the circle has left \(A\) and remains out through angle \(0.35\). Since \(p\in A\), its forward distance to the beginning of a complementary component of angular length at least \(0.32\) is at most \(28\delta\).

Conditional on the oriented great circle, the random start point \(p\) is uniform around it (equivalently use the first two columns of a Haar rotation). On any such circle the open complement of \(A\) has at most \(2\pi/0.32\) components of length at least \(0.32\); if it is the whole circle no starting point in \(A\) is possible. The fraction of start points within the preceding \(28\delta\) of a qualifying component is thus at most \(28\delta/0.32\). The tube event implies membership in this ordered-arc event for at least a quarter of the tangent directions. Dividing the last bound by \(1/4\) proves (1). No smoothness of \(E\) or bound on the number of all short complementary components is needed.

## 2. Ten evaluations, then a uniform cone gap

At the critical radius the [Petersen-footprint calculation](https://github.com/eliottcassidy2000/math/commit/165243312ae920e3e8ed297dbfdc5f730010e5e2) gives the ten possible equality endpoints \(- (v_i+v_j)/\sqrt2\) on the sphere of radius \(R_0\), with \(v_i\) the centered unit-edge simplex vertices. Its quantitative stability statement is that a unit pair in a common cone with both squared norms at most \(3/10+\epsilon'\), for \(0\le\epsilon'\le10^{-6}\), has each endpoint within \(20\sqrt{\epsilon'}\) of a mark. We apply this to near-unit pairs by homothety, not by assuming their midpoint is an exact diametric midpoint.

Under one Haar rotation each of the ten marks has the uniform spherical law, regardless of their dependence. By (1) the probability that at least one falls in the closed \(\delta\)-tube is at most \(3500\delta=7/8\). For any of the remaining rotations, suppose a pair in one cone has distance \(d\) with \(d^2\ge1-e\). Scaling about zero by \(1/d\) keeps it in that cone and gives a unit pair with squared norms at most \((3/10+e)/(1-e)\). The excess \(\epsilon'\) over \(3/10\) is at most \(1.31e\). Scaling the footprint estimate back, the original endpoints are each within
\[
 20\sqrt{1.31e}+eR_0 < \delta
\]
of a mark, because \(1-d\le e\). These endpoints automatically have norms in \([0.54,0.55]\), so they belong to \(E\). This contradicts the choice of rotation. Thus all five closed cells have squared diameter at most \(1-e\), and any tie-breaking produces a partition with that uniform bound. The proof uses the diameter-one constraint in the definition of \(A\); a ball at the critical radius itself has larger diameter and does not contradict it.

The [Petersen archive](https://github.com/eliottcassidy2000/math/commit/744cd2b3cb1065ce3ce29de674b9544f4bff9c17) supplies the finite list. The [June width-versus-measure reduction](https://github.com/eliottcassidy2000/math/commit/51badf5e3d5512af3e7bbd8ed29f89a3e1e5116d) suggested estimating the bad rotations by measure, and the seminar's [break-conditioned cut](https://app.slack.com/archives/C0CR5PHT4LR/p1796931562925579) suggested changing which object is held fixed—in this proof, condition on the oriented circle and charge only the long exit arcs it actually contains.
