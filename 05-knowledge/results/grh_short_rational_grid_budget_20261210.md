# A 21-point rational window with GRH spectral budget below 29.68

**Proved, with an exact rational replay.** The leading continuum absolute budget in the [differential GRH test](grh_fixed_arbitrarily_narrow_differential_window_20261210.md) is strictly below \(29.68\), using 21 positive rational weights and four fixed exponential boxes. This is lower than the sharp \(32\) for PSD profiles; it is a completely specified window family, not just approximation by a sufficiently fine mesh. All 20 nontrivial polynomial roots lie **on** the unit circle, so there is no need to compute reflected algebraic roots. The budget is not claimed optimal. Neither GRH nor a particular finite cutoff is proved here.

## 1. Polynomial and window

Use the following integers, starting at the central coefficient:
\[
    (b_0,\ldots,b_{10})=(796,1566,1502,1396,1254,1081,884,675,465,270,111).
\]
They sum to \(10^4\). Put
\[
  B(u)=10^{-4}\sum_{j=0}^{10} b_j T_j(u),\qquad
  P(z)=10^{-4}\left(b_0 z^{10}+\tfrac12\sum_{j=1}^{10} b_j(z^{10+j}+z^{10-j})\right).
\]
Here \(T_j\) is the Chebyshev polynomial, so \(P(z)=z^{10}B((z+z^{-1})/2)\). For each
\[
 -989,-917,-755,-557,-300,-37,241,493,715,885
\]
the signs of \(B(k/1000)\) and \(B((k+1)/1000)\) are opposite, as checked by the integer recurrence in the replay. There are ten disjoint intervals strictly inside \((-1,1)\). Degree ten then proves that these account for every root (all simple); each gives a conjugate pair on the unit circle of \(P\). No root is at 1 since \(P(1)=1\).

For any rational \(A>1\), set \(w=\log A\), \(L=24w\), \(\sigma=3/2\). Form \(G\) as the convolution of the four probability densities \(c_j e^{jt}{\bf1}_{[0,w]}\), \(j=1,2,3,4\), with the point mass mixture having weights \([z^k]P(z)\) at \(kw\). Set \(K(e^{-t})=e^{\sigma t}G'(t)\). Exactly as in the [algebraic transport construction](grh_algebraic_profile_transport_root_reflection_20261210.md), this is a \(C^1\) kernel supported on \([A^{-24},1]\), algebraic at rational arguments. Its Mellin transform has factors \(s-\sigma\), \(P(A^{\sigma-s})\), and the four box quotients. The only zeros of the polynomial factor lie on \(\Re s=\sigma\); the box zeros lie on \(\Re s=\sigma+j\). Thus there is no zero in the required detection strip, and the multiplier is strictly negative on its real part by positivity of the base convolution. Positive **log density** does not mean PSD: \(B(\cos 2x)\) changes sign.

## 2. Budget and rational enclosure

Rescale by \(L\) and let \(A\downarrow1\). The limiting Fourier modulus is
\[
  |\operatorname{sinc}(y/48)|^4\,|B(\cos(y/24))|.
\]
The weighted integral \(J=\int_0^\infty y|\widehat G_{\rm scaled}(y)|\,dy\) in that limit is therefore
\[
             J=2304\int_0^\infty |f(x)|\,dx,\qquad
             f(x)=x\operatorname{sinc}^4(x)B(\cos 2x).
\]
The ordinary box quotients have integrable uniform bounds after multiplying by the differential factor. Hence the [ordinate scaling argument](grh_narrow_window_semicircle_spectral_budget_20261210.md#1-from-dirichlet-ordinates-to-a-continuum-budget) gives leading actual-ordinate constant \(WJ/\pi\) in units \(L^{-2}\log(1/L)\), uniform in the bounded unweighting tilt, for the chosen finite family of total weight \(W\).

The [replay](../../04-computation/experiments/grh_short_rational_grid_budget_20261210.js) gives a strict rational upper bound \(J<29.68\), as follows.

- The tail \(x\ge256\) contributes at most \(2304/(2\cdot256^2)\), since \(|B(\cos 2x)|\le1\).
- Set \(a(x)=10^{-4}\sum b_j\cos(2jx)\). The first and second frequency moments of the weights are \(<8\) and \(<78\), so \(|a'|<8,\ |a''|<78\). On \([0,1]\) use \(\operatorname{sinc}x=\int_0^1\cos(tx)\,dt\) to get \(|f''|\le135\). On \([r,2r]\), \(r\ge1\), write \(f=x^{-3}\sin^4(x)a(x)\), giving \(|f''|\le158/r^3+72/r^4+12/r^5\).
- Split each of \([0,1], [1,2],\ldots,[128,256]\) into \(N=4096\) pieces. The integral of \(|f|\) is bounded above by the trapezoids of the absolute endpoint values plus \(h^3\sup|f''|/12\) per piece: interpolate **signed** \(f\) and use the triangle inequality before taking the integral. This is valid at every sign change. With the factor \(2304\), the total interpolation allowance is at most \(2304(135+8\cdot158+72+16)/(12N^2)\).
- Endpoint ordinates are computed in fixed point with denominator \(2^{100}\). The exact grid makes \(x/256\) representable. The cosine and sine Taylor sums on \([0,1]\) keep terms through degrees 24 and 25. Each term accrues at most \(4\cdot2^{-100}\) error by the factorial recurrence, and the alternating-series error is at most \(1/26!\), giving coordinate errors \(<2^{-85}\). Doubling the angle nine times (including the extra doubling for \(2x\)) costs at most a factor 6 per multiplication; thus both \(e^{ix}\) and \(e^{2ix}\) have coordinate error \(<2^{-61}\). The ten successive powers of the latter have coordinate errors \(<6^{10}2^{-61}<2^{-35}\): for errors \(e_1,e_2\le1/2\) the product error is at most \(3(e_1+e_2)+2^{-100}\). Dividing by positive \(x\ge2^{-12}\) gives sinc error \(<2^{-48}\). Exact \(|x\operatorname{sinc}^4 x|\le1\); even the crude Lipschitz bound \(8x\) on the sinc factor for these errors is sufficient. Adding fixed-point multiplication roundoffs gives absolute endpoint error \(<2^{-30}\). The replay adds the corresponding allowance \(2304\cdot256\cdot2^{-30}\).
- The trapezoid contribution is about \(29.62271\) (display only). All bounds and the final comparison with \(2968/100\) use integer arithmetic.

## 3. What the finite carrier preserves

[S249](../../00-navigation/S249.md) argues to choose the carrier before fitting a recurrence. Here the carrier is the even trigonometric polynomial: its Chebyshev variable simultaneously retains the weighted modulus and gives an exact root-sign test for the safe Mellin strip. A generic norm fit would retain only the first predicate. This construction specializes the earlier root-reflection theorem but supplies literal coefficients, a lower budget, and an independent certificate without algebraic root approximations. The extensive sign changes in the harmless Fourier direction are necessary data, not a defect to remove.
