# The Klein late-prime pole test: use one Dedekind marker for both orientations

**CONDITIONAL** on RH for the Dedekind zeta function of the full fixed field \(L\). The test below is arithmetic and does not assume Artin holomorphy. The inequality tested is **OPEN**, not an independent proof of RH or of Artin holomorphy.

**Inheritance.** Start from the [Klein signed prime balance](klein_artin_oriented_prime_balance_20261208.md), the [same-pair, different-loop card](klein_weil_triangle_quaternion_lift_20261208.md), the [late-transport certificate](https://github.com/eliottcassidy2000/math/commit/eca4ddc738), and the [overlapping Haar observer](https://github.com/eliottcassidy2000/math/commit/2949a1cb25d0178f91273c0b9430ff9ffee7ed32). The older [signed prefix Hall board](https://github.com/eliottcassidy2000/math/commit/abc41d4587) preserves signs before pricing a deficit; the concurrent [two-lobe reference cancellation](https://github.com/eliottcassidy2000/math/commit/a8a8cc194c) illustrates why a background subtraction alone does not control the prime discrepancy. Here the discarded information is *which zero cluster* supplies a sampled lobe. The Dedekind marker restores it without a zero list. This is an analytic comparison, not an unweighted tournament realization.

## 1. Late-only Artin numerator

Let \(L/K\) have group \(\mathrm{PSL}_2(\mathbf F_7)\) and let \(\chi\) be either of its complex degree-three characters. Fix \(0<\alpha<1\) and a real, even, nonnegative \(h\in C_c^\infty(\mathbb R)\) with integral 1 and support in \(\alpha\le |u|\le1\). Use \(\widehat h(v)=\int h(u)e^{ivu}\,du\); \(\widehat h(0)=1\). Let
\[
 B_{\chi,Y}(t)=-{2\over Y}\Re\!\!\sum_{\mathfrak p\ \mathrm{unram}}
 {\chi(\mathrm{Frob}_{\mathfrak p})\log N\mathfrak p\over (N\mathfrak p)^{1/2+it}}\,
 h(\log N\mathfrak p/Y).
\]
Only prime ideals with \(e^{\alpha Y}\le N\mathfrak p\le e^Y\) are read. Denote the signed Artin order at \(1/2+i\gamma\) by \(b_\chi(\gamma)\). Then on any fixed compact interval of ordinates,
\[
 B_{\chi,Y}(t)=\sum_\gamma b_\chi(\gamma)\widehat h(Y(\gamma-t))+O(e^{-\eta Y})
 \tag{1}
\]
for some \(\eta>0\) depending on the window; constants can depend on the fixed field and ordinate interval.

Indeed, under RH for \(\zeta_L\), every nontrivial Artin divisor is supported on its line zeros by the degree-zero cyclic restriction argument. Brauer induction applies the [Weil formula](https://arxiv.org/abs/math/0101068) linearly to Hecke factors, using the test \(Y^{-1}h(u/Y)e^{-itu}\). Only signed divisor orders are used. Since \(h\) vanishes near zero, the conductor term is zero and the archimedean integral is exponentially small from the exponential decay of its density away from zero. The finitely many ramified Euler factors contribute an exponentially small tail. The square-class average of \(\chi(g^2)\) is zero, either from the non-real Frobenius–Schur indicator or from the character table. Under Dedekind RH, [effective Chebotarev](https://websites.umich.edu/lagarias/PUBLICATIONS/papers.html) bounds its prime log-weight prefix by \(O_L(x^{1/2}\log^2(x+2))\). Partial summation on \(N\mathfrak p\ge e^{\alpha Y/2}\) bounds the square term by a polynomial in \(Y\) times \(e^{-\alpha Y/4}\) on compact \(t\)-ranges. For powers \(j\ge3\), on support
\((N\mathfrak p)^{-j/2}\le e^{-\alpha Y/12}(N\mathfrak p)^{-5j/12}\);
the remaining prime-power series with log weight converges absolutely. This proves (1).

At a fixed \(t\), (1) is \(b_\chi(t)+O_N(Y^{-N})\) for every fixed \(N\). This follows from Schwartz decay and ordinary Hecke zero counting (absolute signed multiplicities bounded by a finite sum of Hecke multiplicities). It is a residue readout from a moving late band, not the radial log-slope limit.

## 2. Shared arithmetic marker corrects the lobe sign

Compute the corresponding full explicit-formula readout \(M_Y(t)\) for \(\zeta_L\), including its known pole terms, gamma terms and prime powers. Thus with the same Fourier convention
\[
 M_Y(t)=\sum_\gamma m(\gamma)\widehat h(Y(\gamma-t)),\qquad
 m(\gamma)=\operatorname{ord}_{1/2+i\gamma}\zeta_L>0 .
\]
This readout is computed on the arithmetic side and uses the same late support for every prime-power norm; the pole main terms must be subtracted exactly in the explicit formula convention. Do not drop them. The annular support removes early prime terms, but is not a numerical stability claim for that subtraction.

On a fixed compact interval, uniformly where \(|M_Y(t)|\ge1/2\), for all sufficiently large \(Y\) there is a unique nearby Dedekind ordinate \(\gamma\) with \(|t-\gamma|=O(1/Y)\). To see this, take the finitely many ordinates within distance one and use Schwartz decay outside \(R/Y\) about them for a sufficiently large fixed \(R\). The farther tail is \(O_N(Y^{-N})\); the finitely many \(R/Y\)-neighborhoods eventually separate. On the neighborhood of \(\gamma\), all other terms are \(O_N(Y^{-N})\) uniformly, so
\[
 {B_{\chi,Y}(t)\over M_Y(t)}={b_\chi(\gamma)\over m(\gamma)}+O_N(Y^{-N}).
 \tag{2}
\]
The same factor \(\widehat h(Y(\gamma-t))\) divides out on either sign of a lobe. A naive upper/lower one-sided condition without this marker is invalid: the real Schwartz function \(\widehat h\) has integral \(2\pi h(0)=0\) but \(\widehat h(0)=1\), so even a positive far-isolated unit zero produces a negative lobe.

## 3. Exact finite-grid comparison, and the missing estimate

Choose \(c>0\) small enough that \(\widehat h(v)\ge3/4\) for \(|v|\le c\), and sample any fixed compact interval with mesh at most \(c/Y\), using \(O(Y)\) time addresses. Take endpoints not equal to Dedekind zero ordinates. Each interior zero has a retained grid address (\(|M_Y|\ge1/2\)) for large \(Y\). There is no need to know locations or gap sizes to define the grid. From (2), the two degree-three Artin factors have no poles in that interval if and only if for all sufficiently large integer \(Y\), every retained grid point satisfies
\[
 \frac{B_{\chi,Y}+B_{\bar\chi,Y}}{M_Y}
 \ge
 \left|\frac{B_{\chi,Y}-B_{\bar\chi,Y}}{M_Y}\right|-\frac1Y .
\]
The error follows by taking \(N\ge2\). A pole fails by a fixed negative order ratio on its cluster, whereas no poles gives the inequality even at a negative lobe. This is a rigorously centered inequality pairing the signed even and odd prime responses against a common physical reference. It proves no arithmetic bound of the displayed kind: that is the live problem. The number of time addresses is linear in \(Y\), not the number of prime ideals used per address. 

## 4. A better marker removes the Dedekind pole

Replace the full marker everywhere by the explicit-formula readout of \(Z_{\rm rel}=\zeta_L/\zeta_K\). In the open critical strip its orders are \(m_{\rm rel}=m-a\), with \(a=\operatorname{ord}\zeta_K\). This is a positive marker that contains **all** nontrivial Artin divisors. Direct proof: the local virtual character \(\Theta\) has \(|\Theta(g)|\le m\) by its honest restrictions to cyclic groups, while \(a=|G|^{-1}\sum_g\Theta(g)\). Hence \(a\le m\). Equality forces \(\Theta(g)=m\) at every group element, and then all nontrivial coefficients vanish. Under RH for \(\zeta_L\) the relative zero support is therefore on the line, and all the uniform-grid and ratio conclusions remain valid with \(m_{\rm rel}\) in place of \(m\). The pole terms at \(0,1\) cancel, because both completed Dedekind zeta functions have simple poles there. Unlike the full marker, the relative marker has no exponentially large pole main term to subtract. Its own prime powers and gamma term remain part of the exact arithmetic readout.

The relative bound for a degree-three pole needs both mixed inequalities; merely subtracting the base order from a full-field bound is invalid. For example, if \(b=-r\) and \(U=b+P+E\ge0\), then \(P+E\ge r\), but \(d=P-f\) may be negative. Using \(c\ge-(P+E)\) nevertheless gives \(Q\ge f-r-P\) (dropping no term except using that lower bound). Equivalently \(f\le Q+r+P\). Therefore
\[
 m_{\rm rel}=d+4E+5P+3Q
 \ge 4E+5P+2Q-r
 \ge 3r .
\]
The symmetric bound holds for a pole of \(\bar\chi\). This threshold is sharp for the restriction inequalities: the vector \((r,-r,-r,-r,r,r)\) has \(P=Q=0,\ E=r,\ A=0\), and gives \(m_{\rm rel}=3r\). It is an admissible virtual multiplicity pattern, not an example of a pole.

If the opposite orientation is nonnegative (\(c\ge0\)), then \(Q\ge-r+E+f\), giving instead \(m_{\rm rel}\ge5E+6P+2Q-r\ge4r\). Equality at the lower \(3r\) threshold forces \(P=Q=0,\ E=r,\ b=c=d=-r,\ f=r,\ a\ge r\): it requires simultaneous poles in both orientations and in dimension six, at a base-field zero. A pole visible in just one orientation costs at least \(4r\) in the relative marker.
