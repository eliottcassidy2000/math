# Exact balanced records for competing Pollock prime rails

2026-12-10 · Lagrange

**PROVED.** Use the four-slot large-prime local products \(S_T,S_I\) for tetrahedral and icosahedral numbers, deleting a fixed finite bank containing all primes dividing the cubic coefficients and all primes at most 5. There is an explicit corner constant \(C_{TI}\) such that
\[
 \max_{1\le N\le X}S_T(N)S_I(N)\sim C_{TI}(\log\log X)^2,\qquad
 \max_{1\le N\le X}\min(S_T(N),S_I(N))\sim \sqrt{C_{TI}}\log\log X .
\]
In the joint independent-prime Haar model (the two factors use the **same** \(U_p\) at each prime), for every fixed \(a,b>0\) with \(ab=C_{TI}\),
\[
 \log\Pr(\mathcal S_T>a\log y,\ \mathcal S_I>b\log y)=-(1+o(1))y .
\]
This is a genuine competition of local coefficients and a balanced joint-tail statement, not a simultaneous representation result.

The [single-series sharp tail](pollock_four_singular_series_sharp_cutoff_tail_20261210.md) spends a prime on one advantageous digit. Here two different figurate families compete for that digit. The useful invariant is the **maximum of the local product**, not the product of local maxima.

## A cubic rail calculation

For an odd cubic \(g(y)=Ay^3+By\) with \(AB\) a unit, count \(\sum_{i=1}^4 g(y_i)=K\) at odd primes \(p>3\). After negating the last pair and using sums \(s,t\) and differences \(d,e\), the equation becomes
\[
 h(s)-h(t)+3Asd^2-3Ate^2=4K,\qquad h(s)=As^3+4Bs .
\]
When \(s,t\ne0\), the \(d,e\) count is \(p-\chi(st)+p\chi(st)1_{h(s)-h(t)=4K}\). The sum of the plain character term vanishes. When \(K\ne0\bmod p\), the paired cubic has no line factor (the cubic and quadratic coefficients of a putative line force zero intercept, and the constant then forces \(K=0\)). Its normalization has genus at most one. The double cover by \(\sqrt{st}\) is genuinely quadratic: at \(s=0\) choose a simple root of \(h(t)=-4K\), which is nonzero and makes \(s\) a uniformizer. The genus is bounded independently of \(p,K\) since the defining degrees are fixed. Hasse–Weil on the cover and its base therefore gives a twisted sum \(O(\sqrt p)\). The one-zero pair cases contribute \(p^2+O(p^{3/2})\) each by the quartic character sum, non-square because multiplying by the square of the nonzero coordinate leaves a simple root at zero. Together the terms give \(p^3+O(p^{3/2})\).

When \(K=0\), the diagonal \(s=t\) gives a \(p^2+O(p)\) correction, and the collapsed origin \(s=t=0\) gives exactly \(p^2\). The other component of the paired curve is \(s^2+st+t^2=-4B/A\); the ratio substitution \(t=rs\) reduces its twist to a cubic quadratic-character sum (with finitely many exceptions), hence \(O(\sqrt p)\). The axis contribution retains the same form as above, now with a quadratic character sum after canceling the one coordinate. Simple stationary points of \(g\) give the uniform primitive-conductor bound \(O(p^{-j})\) for the fourfold density correction at depth \(j\), by square-root stationary phase on each slot, as in the [local product proof](pollock_four_tetrahedra_local_cubic_discriminant_20261210.md). Thus for a shifted cubic with constant term \(c\) the logarithmic density is \(2\,1_{N=4c\bmod p}/p+O(p^{-3/2})\). This includes affine index changes whose slopes are units.

For the tetrahedral cubic \(c=0\). For the icosahedral cubic use \(v=3n-1\), with \(I(n)=(5v^3+3v+8)/54\); its rail is \(27N=16\bmod p\). At every retained prime these two rails are disjoint.

## Maximum product and joint rarity

At a retained prime put \(M_p^*=\max_{u\in\mathbf Z_p}\sigma_{T,p}(u)\sigma_{I,p}(u)\) and set \(M_p^*=1\) at an omitted prime. Then
\[
 C_{TI}=e^{2\gamma}\prod_p(1-1/p)^2M_p^* .
\]
Indeed the product log is \(2B_p/p+O(p^{-3/2})\), where \(B_p\) records membership in either rail. Disjointness is essential: the two \(2/p\) bonuses cannot be added at any one digit. The finite-height product upper bound follows by capping through \(y=\log X\); for larger primes, the sum of \(1/p\) over contributors is \(O(1/\log y)\) because all such primes divide the nonzero integer \(N(27N-16)=O(X^2)\). Strong Mertens gives the constant. The upper bound on the best minimum follows by taking a square root.

In the Haar model \(B_p\) has mean \(2/p\) at retained primes instead of \(1/p\). In the sharp-tail moment upper proof this changes the logarithmic transition for \(p\le y\) by at most \(O(1)\) per prime and leaves the summation bounds on \(p>y\) unchanged. With tilt \(y\log y/2\), the moment cost is therefore still \(-y+o(y)\) after subtracting the log threshold \(C_{TI}(\log y)^2\). A joint exceedance must exceed that product threshold, proving the joint upper bound.

## Balance the two logs without spending another prime

For the lower bounds require both local factors near the **product** maximizer on a bank through \(z=(\log y)^4\), to total log error \(o(1/\log y)\). This takes log probability cost \(o(y)\) by the geometric conductor tails. At \(z<p\le Y\) assign one of the two rails, with \(Y=(1+\delta)y\) for the Haar lower bound. Summable local errors make the combined log product differ from the maximal partial product by \(o(1/\log y)\). To tune the log ratio, initially assign all these primes to the icosahedral rail, then switch them one by one. Each switch changes the log ratio by \(4/p+O(p^{-3/2})>0\); the largest jump is \(O(1/z)\), and the extremes bracket any fixed desired ratio because \(\sum_{z<p\le Y}1/p\) grows faster than \(\log\log z\), the bank's possible log imbalance. Thus one can obtain \(\log(a/b)+o(1/\log y)\). At these large primes the factors on the chosen residues are uniform to summable error, so no higher digits need to be fixed. Every factor beyond \(Y\) has log at least \(-O(p^{-3/2})\) individually.

The slack in the product from \(Y=(1+\delta)y\) then makes both separate Haar thresholds hold. The assigned residue vector costs \(\exp[-(1+\delta)y+o(y)]\); let \(\delta\downarrow0\). For the finite-height record lower bounds instead take \(Y=(1-\epsilon)\log X\), prescribe equal partial logs, and realize the digits by one CRT class of modulus \(X^{1-\epsilon+o(1)}\). There is such an integer up to \(X\); each tail is bounded below by summable error. This gives the matching asymptotic constants.

The joint Haar tail need not transfer automatically to finite heights. Expanding the union-of-two-rails indicators introduces CRT classes of modulus potentially greater than \(X\); unlike a single divisibility rail, those classes cannot simply be dropped. The finite-height assertions above are record maxima, not an integer joint-tail census.
