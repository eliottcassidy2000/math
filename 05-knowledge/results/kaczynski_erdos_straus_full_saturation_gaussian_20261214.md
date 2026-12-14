# The near-quarter row Gaussian law through the saturation scale

[Euler's smaller-cutoff law](https://github.com/eliottcassidy2000/abstract-structures/commit/8fa6dbb7fc90fe0b2f9f26a34f73444dafac45da) keeps residuals above \(Lh(L)\), \(L=\log\log X\), because repeated witnesses then cost \(o(L)\). Below that scale they no longer can be treated as negligible. The right replacement is **occupancy**, which gives a finite explicit correction at Gaussian scale and lets us include **every eligible residual**.

## Statement

Use the [three-target prime model](https://github.com/eliottcassidy2000/math/commit/7fb67a3eb7aa2bd18bfb6125bd19c38b93c3059d): a uniform prime \(p\in[X,2X]\), \(p\equiv1\bmod4\), \(L=\log\log X\), \(M=(\log X)^A\), \(Y=\exp((\log X)^\varepsilon)\), \(Z=\exp(\log X/L^3)\), with fixed \(A>0,\ 0<\varepsilon<1\). Keep *all* \(1<m\le M\) with \(m\equiv3\bmod4\). A row with first denominator \(x=(p+m)/4\) earns label \(i\) if some prime \(Y<q\le Z\) divides \(x\) and \(q\bmod m\) is the prescribed target \(-1,-p\), or \(-p^{-1}\) for that label. Let \(R_i\) count distinct rows separately in each label.

Put \(a=1-\varepsilon\), \(W_X=aL-3\log L\). Let
\[
V=\prod_{\ell\ {\rm odd\ prime}}(1-1/\ell)^{-B_\ell},
\quad B_\ell\ {\rm independent},\quad \Pr(B_\ell=1)=1/\ell,
\qquad C=\tfrac14\mathbb E V .
\]
Let \(\gamma\) be Euler's constant, and set
\[
\beta_a=\tfrac14\mathbb E\!\left[aV(1-\gamma-\log(aV))\right],\qquad
\mu_X=C(AL-\log L)W_X+\beta_a L.
\]
Then the vector \(((R_i-\mu_X)/L)_i\) tends to three independent centered Gaussians of variance \(CAa\). Equivalently each normalization by \(\sqrt{CAa}\,L\) yields a standard normal. Priority tie-breaking on a row with several labels has the same Gaussian fluctuations but different centers, computed below. This is an all-residual statistic for the **single-auxiliary-prime certificates** only, not for all representations of \(4/p\).

## High contacts remain Gaussian

Write \(C_i^{>L}\) for the number of labeled contacts \((m,q)\) with \(m>L\), before deduplicating witnesses. The fixed-moment transfer and categorical-to-Poisson proof of the source apply to these *contacts* with lower endpoint \(L\). Indeed the conditional-mean concentration uses just \(L\to\infty\) in the [Minkowski tail argument](https://github.com/eliottcassidy2000/abstract-structures/commit/8fa6dbb7fc90fe0b2f9f26a34f73444dafac45da); only the omitted last step comparing contacts to rows needed \(H/L\to\infty\). The expected count affected by label coincidences is \(O(L\sum_{m>L}2^{\omega(m)}/\phi(m)^2)=o(L)\). Thus the high contacts have the independent centered Gaussian law with center \(C(AL-\log L)W_X\) and scale \(L\). The harmonic-sum error is \(o(L)\) after multiplication by \(W_X\); no sharper bound is required here.

## Occupied rows at \(m\asymp L\) concentrate around their deterministic Poisson means

Define the row rate \(\lambda_m=W_X/\phi(m)\). For any fixed \(0<\delta<1<T\), in the range \(\delta L\le m\le TL\) the row count for each label differs from the sum of \(1-e^{-\lambda_m}\) by \(o_P(L)\). Here is a fixed-moment justification that does not require moving-order estimates for primes.

First restrict to \(m/\phi(m)\le K\), with \(K\) fixed, so the rate is bounded in terms of \(K,\delta\). The omitted positions cost \(O(TL/K)\) deterministically, both for row counts and for their proposed Poisson centers, since \(m/\phi(m)\) has bounded average. On the remaining positions approximate the indicator of a nonzero count by the odd Bonferroni polynomial \(P_J(N)=\sum_{j=1}^{J}(-1)^{j+1}\binom Nj\). It is pointwise an upper bound; the excess is bounded by \(\binom N{J+1}\). The source's fixed mixed factorial moments apply to the resulting total polynomial and its square, at fixed degree at most \(2(J+1)\), including collisions on the same \(m\). To see why the variance is small, for a single label the model has independent auxiliary-prime draws with at most one possible occupied row per draw. Replacing those categorical draws with independent indicators in the Poisson splitting argument gives independent Poisson row counts to the required aggregate factorial-moment errors \(O_J(M^2Y^{-1}(1+L)^{O(J)})\). Conditional single-label intensities are uniformly \(\lambda_m+O((\log X)^{-K'})\) by Siegel–Walfisz, regardless of the small-modulus coordinates; no priority rule is needed for this one-label calculation. [Maynard's use of Bombieri–Vinogradov](https://annals.math.princeton.edu/wp-content/uploads/annals-v181-n1-p07-p.pdf#page=8) supplies the standard fixed-modulus-product transfer used by the source. Thus the variance of the total polynomial is \(O_{J,K,\delta,T}(L)+o(1)\), while its total expected excess over occupancy is at most \(O(TL)\) times a bounded-rate Poisson factorial-moment tail. Make the latter coefficient arbitrarily small by fixing sufficiently large odd \(J\), and then let \(X\) grow, using Markov and Chebyshev. Finally choose \(K\) arbitrarily large in terms of the desired error. The same model with linear polynomials proves that the contact total on \(L<m\le TL\) differs from \(\sum\lambda_m\) by \(o_P(L)\). Taking three fixed labels does not alter these probability bounds.

## Pass from the compact window to all residuals

Below \(\delta L\), the number of possible rows is at most \(\delta L\), independently of the number of witnesses. Above \(TL\), the expected difference between contacts and distinct rows is \(O(L^2\sum_{m>TL}\phi(m)^{-2})+o(1)=O(L/T)\), by the tail bound and two-factor moment transfer in the preceding [smaller-cutoff result](https://github.com/eliottcassidy2000/abstract-structures/commit/8fa6dbb7fc90fe0b2f9f26a34f73444dafac45da). The probability corrections are therefore arbitrarily small on scale \(L\), by taking \(\delta\downarrow0,\ T\uparrow\infty\). The same bounds apply to the deterministic proposed corrections by \(0\le1-e^{-z}\le1\) and \(0\le z-(1-e^{-z})\le z^2/2\). Consequently, adding back the rows changes each high-contact statistic by a deterministic occupancy term, up to \(o_P(L)\):
\[
R_i-C_i^{>L}
=\sum_{\substack{m\le M\\m\equiv3\ (4)}}
\left(1-e^{-\lambda_m}-{\bf1}_{m>L}\lambda_m\right)+o_P(L).
\]
A single witness belonging to several labels can be assigned priority at cost \(o_P(L)\) above \(\delta L\), by the bound \(O(L\sum_{m>\delta L}2^{\omega(m)}/\phi(m)^2)=o(L)\); below it the row loss trivially costs \(O(\delta L)\). In contrast distinct witness primes can mark the same row with different labels at order \(L\). Assigning priority **to the entire row** therefore requires the additional correction below.

## Compute the deterministic saturation constant

On a compact interval of \(m/L\), the joint empirical law of \(m/L\) and \(m/\phi(m)\), with \(m\equiv3\bmod4\), is \(du/4\) times the law of \(V\). For a fixed finite set of odd primes this is CRT and Riemann sums, since divisibility by each such prime has proportion \(1/\ell\) in a fixed odd class. To pass to all primes, expand \(m/\phi(m)=\sum_{d\mid m}\mu^2(d)/\phi(d)\); on \(m\le TL\) the total normalized error from terms involving a prime above \(Q\) is bounded by \(T\sum_{d:\,P^+(d)>Q}\mu^2(d)/(d\phi(d))\to0\). On \(\delta\le m/L\le T\) the integrand is Lipschitz in the ratio. The quadratic tail is integrable because \(V\) has finite second moment by its convergent Euler product. With \(W_X/L\to a\), the limiting correction divided by \(L\) is therefore
\[
\tfrac14\mathbb E\!\int_0^\infty
\left(1-e^{-aV/u}-{\bf1}_{u>1}\frac{aV}{u}\right)du .
\]
For \(z>0\), the integral with \(z=aV\) equals \(z(1-\gamma-\log z)\). For example, truncate at \(R\), differentiate in \(z\), and use \(\int_{z/R}^\infty e^{-t}dt/t+\log(z/R)\to-\gamma\); integrate the resulting \(-\gamma-\log z\) from zero. Absolute domination for the original combined integrand is supplied by \(1\) on \((0,1)\) and \(z^2/(2u^2)\) on \((1,\infty)\). This proves the displayed center. In particular the deterministic \(O(L)\) saturation term cannot be dropped if one wants a centered, rather than shifted, Gaussian at the fluctuation scale.

**Archive draws.** The [odd quartic double-star saturation](https://github.com/eliottcassidy2000/math/commit/0ef75f6c1f8e0f70b6d49eb15a9b0af4d7a2d438) gives a reminder that the first surplus contacts can change the true observable after a saturation wall. The [twisted completion coupon law](https://github.com/eliottcassidy2000/math/commit/b9bb9cdcbb2f30b00cdd7d945b966c95e9ec93d9) counts physical centers rather than attempted coupons. The [Hadwiger direction-factor result](https://github.com/eliottcassidy2000/math/commit/7343634d9d0081f8eb4b226c895d133074b0d86c) illustrates that restricted test data can still isolate the correct factor; here bounded mixed moments retain exactly the occupancy information without resolving a huge simultaneous modulus.


### Priority among entire rows

Fix an order of the three labels. For priority position \(i=1,2,3\), use the separate center
\[
C(AL-\log L)W_X+\left[\beta_a-Ca\bigl(i\log i-(i-1)\log(i-1)\bigr)\right]L ,
\]
with \(0\log0=0\). The limiting Gaussian vector and covariance are unchanged. Indeed on the compact saturation window the count assigned to \(i\) is the occupied count for the union of the first \(i\) labels minus that for the union of the first \(i-1\). The preceding polynomial argument for a union has rate \(i\lambda_m\) except where targets of a *single* witness coincide. The total expected intensity difference from those coincidences is \(o(L)\) above \(\delta L\) by the same tail. Hence the compact-window integrand is \(e^{-(i-1)z/u}-e^{-iz/u}\), and the same low/high truncations apply (high collisions between distinct labels and witnesses are bounded by the corresponding pair count summed over the nine ordered label pairs). Subtract the baseline \(z/u\) above \(1\) and take the difference of the two \(F(z)=z(1-\gamma-\log z)\) integrals at \(iz\) and \((i-1)z\). This gives the stated correction and explains why priority was harmless above the saturation cutoff, yet does move the Gaussian center when the whole window is retained.


## The whole spatial profile of label collisions

[Gauss's three overlap constants](https://github.com/eliottcassidy2000/math/commit/24bc139e81862cf092a50ee3953bf7f531e21734) are the total masses of a limiting measure. There is a stronger, spatial statement. Fix a designated label set \(S\) of size \(k\ge2\). Put mass \(1/L\) at \(m/L\) whenever row \(m\) carries every label in \(S\). This random finite measure converges weakly in probability on \((0,\infty)\) to the deterministic measure with density
\[
\frac14\,\mathbb E\left[(1-e^{-aV/u})^k\right]\,du.
\]
For rows carrying **exactly** \(S\), multiply the integrand by \(e^{-(3-k)aV/u}\). The same statement on each compact subinterval is true for \(k=1\), but the total mass of that measure diverges at infinity. These are label-occupancy profiles, not counts of raw prime witnesses.

Proof: for a fixed interval \([\delta,T]\) express each Boolean label pattern by finite inclusion-exclusion from the indicators of absence of a union of labels. A union has rate \(|S|\lambda_m\) at all but a negligible coincidence contribution. The compact-window Bonferroni polynomial argument applies also to deterministic bounded weights of \(m/L\); replacing each union indicator by its Poisson mean and taking the CRT/Riemann-sum limit therefore gives the stated density. The mass below \(\delta\) is at most \(\delta+o(1)\) deterministically. For \(k\ge2\) the expected mass above \(T\) costs \(O(T^{-1})+o(1)\): two labeled witnesses either are distinct, giving the \(\phi^{-2}\) tail, or coincide as one prime, giving the vanishing target-coincidence tail already bounded above. This proves tightness and weak convergence against bounded continuous tests. In particular, the totals for pairs and triples are exactly \(2Ca\log2\) and \(3Ca\log(4/3)\) times \(L\) to smaller order, using the same integrals; the overcount of the union is \(3Ca L\log3+o_P(L)\). The density determines where the overcount lies, for instance the mass in every interval of scaled residuals, rather than just its sum.
