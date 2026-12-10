# Angular shell transport saves one dimension factor in the even-dimensional Borsuk bound

In the [explicit even-dimensional rotated-simplex cover](lagrange_borsuk_even_dimension_quantitative_rotated_shell_cover_20261210.md), write \(d\ge4\) even, \(n=d+1,\ k=d/2,\ L=\tfrac12\binom nk\), and \(R_0^2=(n+1)/(4n)\). Combining that proof with the [four-dimensional angular-shell idea](https://github.com/eliottcassidy2000/math/commit/e9527af5), one can use
\[
                   \xi=\frac{\alpha^2}{578\,n^4 L^2},
                      \qquad 0<\alpha\le1/10.
\]
Every diameter-at-most-one set inside squared radius \(R_0^2+\xi\) has all rotated simplex cells of squared diameter at most \(1-\xi\) with Haar probability at least \(1-\alpha\). The previous dimension-uniform denominator was \(200n^5L^2\). By Stirling the new gain is of order \(\alpha^2\,4^{-n}n^{-3}\), one power of dimension larger; the specialized 4D numerical radius bounds remain stronger than these uniform constants.

The ingredient is that the nearest-center latitude tends to the cap pole: its cosine is \(1-O(1/n)\). At that latitude a motion by order \(\sqrt{n\eta}\) in **angle** moves the cosine by only order \(\sqrt\eta\), where \(\eta\) is total available squared-radius and diameter error.

## The dimension factor cancels on converting back from angle

Keep the previous notation for a near-unit pair in one cone, squared radius excess \(\varepsilon\), squared distance at least \(1-\zeta\), and \(\eta=\varepsilon+\zeta\). The established bounds, valid for \(\sqrt\eta\le1/(100n^{3/2})\), put each endpoint within \(2\sqrt{n\eta}\) of its footprint mark at radius \(R_0\), and put each squared endpoint norm in \(R_0^2\pm\eta\). The support function of the normalized antipodes of actual near-unit endpoints then lies within \(11\eta\) of
\(\kappa=(n-1)/(n+1)\) on the endpoint directions.

Write that support function as \(f(u)=\cos\rho(u)\), where \(\rho(u)\) is nearest-center spherical distance. This distance is 1-Lipschitz in spherical distance even when the identity of the best center changes. Normalizing the endpoint and mark gives a chord at most \(4\sqrt{n\eta}+4\eta\), hence an angular difference at most \((41/10)\sqrt{n\eta}\). For a numerical check, the chord is at most \(4.01\sqrt{n\eta}\le0.00802\), and \(2\arcsin(t/2)\le t/\sqrt{1-t^2/4}\).

At the endpoint,
\[
 \sin\rho=\sqrt{1-f^2}
        \le\sqrt{1-\kappa^2+22\eta}
        \le\frac{201}{100\sqrt n},
\]
since \(1-\kappa^2=4n/(n+1)^2\le4/n\). The bound on the second derivative of cosine is one, so if \(\Delta\) is the change in \(\rho\) on moving to the mark,
\[
  |\cos(\rho+\Delta)-\cos\rho|
           \le \sin\rho\,|\Delta|+\tfrac12\Delta^2 .
\]
It follows that both marks hit by a bad pair lie in the band about \(\kappa\) of half-width
\[
 \delta\ \le\ \frac{8241}{1000}\sqrt\eta+
             \bigl(\tfrac{1681}{200}n+11\bigr)\eta
        \ \le\ (17/2)\sqrt\eta .
\]
For the last bound divide the correction by \(\sqrt\eta\), use \(\sqrt\eta\le1/(100n^{3/2})\), and observe that it decreases for \(n\ge5\), with value below \(0.048\) at \(n=5\). The stated constant therefore has slack.

The previous cap-shell estimate gives single-mark probability at most \(2n^2\delta\) when \(\delta\le1/(100n^2)\); half-weighting all marks gives overall failure at most \(17n^2L\sqrt\eta\). Now take \(\varepsilon=\zeta=\xi\). Then \(\sqrt\eta=\alpha/(17n^2L)\), so \(\delta\le\alpha/(2n^2L)\le1/(100n^2)\) (since \(L\ge5\)), and the stability range also holds. The failure bound is \(\alpha\), proving the claim with a strict gap for every successful closed-cell cover.
