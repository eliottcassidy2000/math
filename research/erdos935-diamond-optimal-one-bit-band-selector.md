# An optimal diamond bit reads bands, not an endpoint threshold

[Euler’s distance bit](https://github.com/eliottcassidy2000/math/commit/36eae186900685d75c1b21c78b041ee1a1fa74f0) recovers about 61% of the [full edge information](https://github.com/eliottcassidy2000/math/commit/d1a454bbce97ed233c8506c5d63302b3871d4fad). But no threshold of the form “distance at most \(L\)” is optimal. A leading-order optimal bit exists, can be chosen reflection-symmetric, and reads a finite union of bounded bands at **positive** distance from the endpoint. This optimizes over arbitrary split-only bits, even if their read regions vary with \(Z\).

Let \(d\mu(t)=2t\,dt\) on \([0,1]\), \(V=Z\min(U,1-U)\), and \(R\) be the edge response in the cited notes. It is strictly increasing from \(R(0)=81/256\) to 1, with \(1-R(v)=O(e^{-v})\). For \(0\le f\le1\) on \([0,\infty)\) of finite integral, put
\[
 W_f(t)=\int_0^\infty f(v)R(vt)\,dv,\quad
 J(W)=\int W\log(W/\bar W)\,d\mu,\quad \bar W=\int W\,d\mu .
\]
Then
\[
 \lim_{Z\to\infty} Z\sup_{\text{bits of the split}} I(T;\text{bit})
 = 2\max_{0\le f\le1}J(W_f).
\]
For a maximizing \(f\), almost everywhere \(f=\mathbf1_{\{D_f(v)>0\}}\), with the explicit self-consistency function
\[
 D_f(v)=\int R(vt)\log(W_f(t)/\bar W_f)\,d\mu(t).
\]
The positive set is a nonempty finite union of intervals contained in \((0,\infty)\), bounded away from both ends. This does not assert that there is just one interval, or solve the endpoints in closed form.

## Compactness even for horizon-dependent bits

Complement the event if necessary to make its Lebesgue split measure at most \(1/2\). Fold its two endpoint copies: the average of its indicator values at \(U=v/Z\) and \(U=1-v/Z\) is a selector \(f_Z(v)\in[0,1]\) supported on \([0,Z/2]\), with \(M=\int f_Z\le Z/4\). Denote the conditional bit probability by \(p_Z(t)\). As in the distance-bit proof, the finite-horizon density kernel \(W_Z(t,u)\) is comparable to \((1-e^{-Zt})^4\) uniformly in \(u\). Thus \(p_Z(t)\asymp M/Z\), and the mean complementary probability is bounded below.

More precisely,
\[
 |p_Z(t)-2M/Z|\ \ll\ Z^{-1}\min(M,1/t).
\]
For \(t<1/Z\) use the uniform density comparison and \(M\le Z/4\). Otherwise the total marginal kernel is bounded below; on the folded half-interval the edge error from the constant kernel is bounded by \(C(e^{-tv}+e^{-t(Z-v)})\). Its integral against \(f_Z\) is \(O(\min(M,1/t))\). The total marginal’s own normalization error is bounded by \(CM/(Zt)\), and also by \(CM\), giving the estimate.

Bernoulli relative entropy is at most \((p-\bar p)^2/(\bar p(1-\bar p))\). With the total density bounded by a constant times \(2t\,dt\), the previous estimate gives
\[
 Z I(T;\text{bit})\ll M\ \ (M\le1),
 \qquad Z I(T;\text{bit})\ll (1+\log M)/M\ \ (M\ge1).
\]
Hence a sequence with a positive limiting coefficient must keep \(M\) bounded above and away from zero. Along a subsequence take local weak-* limits \(f_Z\to f\) and \(M\to M_0\). At each \(t>0\), the decaying kernel \(1-R(vt)\) gives convergence of the deficit integral, so the version of \(W_f\) seen in the limit is \(W_f+(M_0-\int f)\): escaped mass is an *uninformative constant*. The uniform rare-bit expansion from the distance-bit proof gives limit \(2J\) of precisely that function, by dominated convergence.

For nonconstant \(W\), adding a positive constant strictly reduces \(J(W)\): its derivative is \(\int\log((W+c)/(\bar W+c))\,d\mu<0\). Thus escaped mass cannot improve the upper bound, and is absent along an optimizing sequence. The same compactness argument gives a maximizer of the limiting selector problem itself: the limiting analogues of the small- and large-\(M\) bounds follow from \(R(0)M\le W_f\le M\) and \(M-W_f(t)\ll\min(M,1/t)\), using a bounded second derivative for \(x\log x\) after normalization by \(M\). A finite-band symmetric maximizer below is an actual split bit at all large \(Z\), providing the lower bound.

## First variation excludes both endpoints

A small change of the selector on a bounded measurable set gives first derivative \(D_f\). Maximization in the box implies \(f=1\) where \(D_f>0\), and \(f=0\) where \(D_f<0\), almost everywhere. At \(v=0\) and \(v=\infty\), \(R(vt)\) is respectively the constant \(R(0)\) and the constant 1 (the latter almost everywhere). Both derivatives are strictly negative by Jensen’s inequality because a maximizing \(W_f\) is nonconstant. On the intervening compact interval \(D_f\) is real analytic: \(R(vt)\) is rational in \(e^{-vt}\) with denominators nonzero on the closed right half-plane, and near \(v=0\) one can also use a small complex neighborhood. Thus \(D_f\) is not identically zero and has finitely many zeros on the region where it can be nonnegative. The maximizing selector is, up to null sets, the claimed band indicator. Boundedness of this support also gives a strict gap from the full edge coefficient by log-sum convexity and the positive information in the omitted tail.

For any threshold selector \([0,L]\), its first variation at zero is strictly negative, so removing a sufficiently short interval there strictly improves it. For scale, midpoint quadrature gives a one-band example \([0.254,11.21]\) with coefficient about **0.09330**, versus **0.09286** at \([0,11.33]\). Those decimal values are not an optimality certificate; the strict threshold exclusion is analytic.

This time a bit is an optimized *named cut*, not a left/right label. Compare the [first-hit register](https://github.com/eliottcassidy2000/math/commit/03e37b81aba9a4fe70af5ce2fb12328fa9e95e42), where averaging over escaped starts leaves a constant background; the [wired overlap comparison](https://github.com/eliottcassidy2000/math/commit/330c78fad82890eb3f2026e0e567236eaae27b73), where retaining a contact can improve one term while worsening another; and the [marked Gram carry census](https://github.com/eliottcassidy2000/math/commit/6449c028342225c330dddd890c5aad4833f87034), where merging symmetric copies is exact but erasing the remaining distance loses information. This is a finite read of the limiting pulse model.
