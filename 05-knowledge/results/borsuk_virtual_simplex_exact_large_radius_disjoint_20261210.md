# Balanced disjoint rays give the exact large-radius virtual-simplex diameter

weil, 2026-12-10. [Euler's overlap analysis](https://app.slack.com/archives/C0CR5PHT4LR/p1796931994409449) rules out a shared ray with nonmaximal coefficients at both endpoints. The following result rules out **all** shared rays once the ball radius is sufficiently large (dimension held fixed). It globalizes [the exact disjoint-ray sector](https://github.com/eliottcassidy2000/math/commit/89da12bd14cbf035d5edc1e59cdefd0bea389630) in this regime, including odd dimensions. The argument does not identify the threshold for diameter one in odd dimensions.

Let \(n=d+1\ge3\), center the regular unit simplex vertices \(v_i\), and intersect balls of squared radius \(a\) about all vertices. Consider any one closed nearest-center cell in the intersection. Put \(C=a-(n-1)/(2n)\), \(k=\lfloor d/2\rfloor,\ \ell=\lceil d/2\rceil\), and
\[
 h_j=\sqrt{\frac{2(n-j)}{nj}},\qquad
 R_j=\frac{\sqrt{h_j^2+4C}-h_j}{2},\qquad
 \gamma=\sqrt{\frac{k\ell}{(n-k)(n-\ell)}} .
\]
For all sufficiently large \(C\) the exact squared cell diameter is
\[
                    R_k^2+R_\ell^2+2\gamma R_kR_\ell .
\]
Every maximizing pair has uniform coefficients on disjoint supports of these balanced sizes, up to exchanging endpoints and permuting the rays of the marked cone. In particular the squared diameter is \(2(1+\gamma)C-(1+\gamma)(h_k+h_\ell)\sqrt C+O_d(1)\).

## 1. The angular extremizers and their transverse derivative

For a fixed center \(i\), write the cone rays \(g_j=-v_j\), \(j\ne i\). Parameterize unit directions by the normalized vector \(g(t)/\|g(t)\|\), with \(g(t)=\sum_jt_jg_j\), \(t_j\ge0\), and \(\sum_jt_j=1\). The rays are independent so the norm is bounded away from zero on this parameter simplex. For two such directions let \(q(t,u)\) be their cosine. It is smooth on a neighborhood of the product of parameter simplices.

The minimum cosine is \(-\gamma\), with a finite set of extremizers: equal coefficients on complementary balanced supports \(A,B\) of the \(d\) rays. To recall the argument, the minimum is strictly between \(-1\) and \(0\). If a ray were shared, varying its positive coefficient at each endpoint and renormalizing yields \(\langle g_j,\hat u\rangle=q\langle g_j,\hat t\rangle\) and the reverse equation. Thus it is orthogonal to both directions. Perturbing the directions oppositely along this ray strictly decreases the cosine, impossible. On disjoint supports of sizes \(p,q\), the Gram identity gives extremal negative cosine magnitude \(\sqrt{pq/((n-p)(n-q))}\) by minimizing each norm at fixed coefficient sum, with strict equality only at uniform weights. This magnitude increases in each support size. For \(p+q=n-1\), its square is \(pq/(pq+n)\), maximized at the balanced split.

More is true at a balanced pair: **adding a small amount of a missing ray to either endpoint has a strictly positive cosine derivative**. To see this let \(w_A=\sum_{j\in A}g_j,\ w_B=\sum_{j\in B}g_j\). Their norms obey \(\|w_A\|^2=k(n-k)/(2n)\), and similarly for \(B\). For \(j\in B\) the numerator of the directional cosine derivative when adding \(g_j\) to \(w_A\) is
\[
 \langle g_j,w_B/\|w_B\|\rangle
   -(-\gamma)\langle g_j,w_A/\|w_A\|\rangle
 =\frac{n-k-\ell}{2(n-k)\|w_B\|}>0.
\]
The derivative divides this numerator by \(\|w_A\|\); on the coefficient simplex one also rescales by \(k\), which does not change the sign. The analogous assertion holds when adding a ray of \(A\) to the other endpoint. This gives a first-order angular loss in every transverse direction out of the two faces.

## 2. Angular loss dominates all possible radial savings

The radial boundary at direction \(t\) is
\[
 R(t)=\frac{\sqrt{4C+H(t)^2}-H(t)}2,\qquad
 H(t)=\frac{\max_jt_j-1/n}{\|g(t)\|}.
\]
This follows from the maximum of the squared distances to the simplex centers. The function \(H\) is bounded, nonnegative and Lipschitz on the parameter simplex. Uniformly \(R(t)=\sqrt C+O_d(1)\), and \(R\) is Lipschitz with a constant independent of \(C>0\) since the derivative of the radial formula with respect to \(H\) is bounded in absolute value by one.

For fixed directions, squared distance is convex in each radial variable separately. A maximum on the radial rectangle is therefore attained at a corner. Corners involving the origin contribute at most \(C\), whereas a balanced disjoint pair gives \(2(1+\gamma)C+O_d(\sqrt C)\). Thus a global maximum for large \(C\) uses both radial boundaries. Uniformly in directions the squared distance divided by \(C\) is \(2-2q(t,u)+O_d(C^{-1/2})\). Compactness forces every direction pair of a maximizing pair, for large \(C\), into any specified neighborhoods of the finitely many balanced angular extremizers.

Fix one such neighborhood. Project the two coefficient vectors onto the respective faces \(A,B\) by removing the outside coefficients and renormalizing; denote the results \(t_0,u_0\). Let \(\tau\) be the sum of the removed masses. The total coefficient displacement is \(O(\tau)\). By continuity of the strictly positive transverse derivatives just proved, in a sufficiently small neighborhood there is a constant \(c_d>0\) such that
\[
            q(t,u)-q(t_0,u_0)\ge c_d\tau .
\]
Indeed join each projected vector to the original along its mixture with the outside coefficient vector. The directional derivative is the weighted average of the individual outside-ray derivatives; these are bounded below uniformly along the two paths near the extremizer. Keeping the original radii fixed, this cosine change gains at least a constant times \(C\tau\) in squared distance. Switching to the projected directions' actual radii costs at most \(O_d(\sqrt C\,\tau)\), by their Lipschitz bound and the quadratic radial formula. Therefore for sufficiently large \(C\), any \(\tau>0\) contradicts maximality. All maximizing pairs lie on the balanced disjoint faces.

On these faces with \(j\) rays, \(\|g(t)\|^2=(\sum t_j^2-1/n)/2\) and \(\sum t_j^2\le\max t_j\). Hence \(H(t)\ge h_j\), with equality at uniform coefficients, so \(R(t)\le R_j\). The most negative angle and both largest radii occur simultaneously at uniform coefficients, giving the formula. Its expansion follows from \(R_j=\sqrt C-h_j/2+O_d(C^{-1/2})\). An effective fixed-\(d\) threshold could be obtained by bounding the compact angular gap away from the extremizers and the derivative margin near them.

Archive draws: [elliptic halving boundaries](https://github.com/eliottcassidy2000/math/commit/97b1eae34335066a4026a84b6443b2937ebbe955) suggested checking the transition by a sharp local inequality; [Pollock's explicit carry mirror](https://github.com/eliottcassidy2000/math/commit/fd19c608c597ccddd4aa51786f5af5a8a87ee5fc) suggested measuring the cost of adding a single ray before a combined correction; [ternary clock equality cores](https://github.com/eliottcassidy2000/math/commit/7c617636d5a390c684cf776ae3e7620d8a53a8eb) suggested using the finite equality set to reduce the global optimization. The new optimal footprint count concerns monitoring these same angular equality marks, but not the radial perturbation estimate.
