# Disconnected labels do not improve the diamond's high-resolution constant

The [consecutive-band law](https://github.com/eliottcassidy2000/math/blob/2d5494949babaf83a1bfa0c125bf4413d011e4f9/research/erdos935-diamond-high-resolution-distance-band-law.md) has the same sharp constant for arbitrary measurable or randomized labels on edge distance. This is an iterated large-horizon result: first use the limiting edge coefficient, then let the number \(M\) of names grow. It does not claim that intervals are exactly optimal for a given finite \(M\).

Use \(R_v(t)=R(vt)\), \(d\mu(t)=2t\,dt\), \(b_v=\mathbb E_\mu R_v\), and \(P_v=R_v/b_v\). Write \(J(f)=\mathbb E_\mu[f\log(f/\mathbb E_\mu f)]\) and \(A(v)=b_v\int (\partial_vP_v)^2/P_v\,d\mu\), which equals the band-law metric. A bank consists of \(M\) selectors \(0\le f_i\le1\) of finite mass with \(\sum_i f_i\le1\); the unused mass is the default (uninformative) label. The coefficient read is \(2\sum_i J(\int f_iR_v\,dv)\). Both deterministic disconnected labels and randomized labels are included. For the best such coefficient \(C_M^*\),
\[
 C_\infty-C_M^*\sim \frac{(\int_0^\infty A(v)^{1/3}dv)^3}{12M^2}.
\]

## Proof

The upper bound on loss uses consecutive bands. For a lower bound consider a sequence with loss \(O(M^{-2})\); otherwise it cannot beat the band construction. Work first on \([0,H]\), with \(H\) fixed. Restricting selectors to that interval, or to any subsets of it, can only reduce the loss charged to them: \(J\) is convex and positively homogeneous, hence subadditive. The unused coefficient is \(2\int (1-\sum_i f_i)J(R_v)\,dv\).

For a finite selector \(f\), its exact contribution to loss is
\[
 2\int f(v)b_v\,D(P_v\Vert\overline P)\,dv,\qquad
 \overline P=\frac{\int f(v)b_v P_v\,dv}{\int f(v)b_v\,dv}.
\]
Here the normalized profiles \(P_v\) have upper and lower bounds independent of \(v\). On \([0,H]\) there is \(c_H>0\) with \(\|P_v-P_w\|_{L^2(\mu)}\ge c_H|v-w|\). Indeed the curve is injective: equality of normalized profiles forces equal normalizers by evaluation at \(t=0\), then strict monotonicity of \(R\) gives \(v=w\). Its continuous derivative has nonzero norm by \(A>0\). The ratio at distant pairs has a positive minimum by compactness, and near the diagonal the differentiability estimate is uniform. The exact loss formula and the quadratic lower bound for relative entropy on the bounded density range therefore bound the loss below by a constant times \(\int f(v)(v-\bar v)^2\,dv\), where \(\bar v\) is its center in ordinary \(f(v)\,dv\) mass. This follows by the pairwise-variance identity for \(P_v\) in the \(f(v)b_v\,dv\) measure and the bounds on \(b_v\).

For every fixed \(\delta>0\), trim each restricted selector to \(|v-\bar v|\le\delta\). The total removed mass is \(O_H(M^{-2}/\delta^2)\). The unused mass on \([0,H]\) need not be \(O_H(M^{-2})\) all the way to zero, but vanishes: \(J(R_v)>0\) for \(v>0\) and has a positive minimum on \([\eta,H]\) for each \(\eta>0\); more precisely this bound applies on \([\eta,H]\), and the omitted mass on \([0,\eta]\) is at most \(\eta\). Thus the retained metric mass tends to \(\int_0^H A^{1/3}\) by first taking \(M\to\infty\), then \(\eta\downarrow0\).

For a trimmed cell \(f\) centered at \(v_0\), the pairwise identity and Taylor expansion of relative entropy give, uniformly on the compact set,
\[
 \mathrm{loss}(f)\ge (1-O_H(\delta)) A(v_0)\int f(v)(v-\bar v_f)^2\,dv.
\]
To see the relative error even for an arbitrarily narrow cell, use the norm weighted by \(1/P_{v_0}\). In that norm \(P_v-P_w=(v-w)(P'_{v_0}+O_H(\delta))\), from the integral of the derivative. The quadratic entropy integrand is within a factor \(1+O_H(\delta)\) of the squared norm after the factor 2 in the loss; both \(b_v\) and the weights in the pairwise identity can be frozen at \(v_0\) with the same error. The derivative norm has a positive compact lower bound. Finally \(f\le1\) implies \(\int f(v)(v-\bar v_f)^2\,dv\ge(\int f)^3/12\): among densities of this mass bounded by 1, the centered interval fills the lowest squared distances first. Replacing \(A(v_0)^{1/3}\int f\) by \(\int f A^{1/3}\) makes only \(1+O_H(\delta)\) relative error. Hence the sum is at least \(1-O_H(\delta)\) times the cube of the total retained metric mass divided by \(12M^2\). Pass to the limits \(M\to\infty\), then \(\delta\downarrow0\), then \(H\to\infty\).

The mechanism is that a good label cannot pool substantial mass at far-apart distances on a compact set, because their normalized responses are separated. Once localized, even a disconnected or fractional read cannot pack its mass more tightly than an interval. This establishes the leading constant without deciding whether two pieces of the same label can improve a finite bank. It makes no claim about the prime blocks in Erdős #935.
