# A multi-notch spectral test reaches every power below square-root carousel rigidity

2026-12-12. **Proved.** Fix 0<|t|≤1. Let Δ=log R_car(t)−log R_K(t) for a bounded balanced skew kernel, and let E be its distance in L¹ to a uniform carousel pullback (on an atomless enlargement when needed). Then as Δ→0,
```
 E ≤ √Δ · exp{ [ (1/4) log(π²/(4t²)) + o_t(1) ]
                    · log(1/Δ) / log log(1/Δ) }.
```
In particular E=O_(t,ε)(Δ^(1/2−ε)) for **every** ε>0. This reaches the square-root *power threshold* imposed by the saturated reversal examples. It does not claim the endpoint estimate E=O_t(√Δ).

The new step after [Kaczynski's Chebyshev filter](kaczynski_carousel_determinant_stability_chebyshev_localization_20261212.md) is to give the test a sign: every candidate nonleading mode contributes nonpositively, while exact zeros remove the first several *carousel* tail modes. Then only the much smaller known reference tail has to be localized. There is no need to locate each candidate mode separately. See also [Euler's parallel named-slot approach](https://app.slack.com/archives/C0CR5PHT4LR/p1797053299459529), which gives the same supremum of powers by locating the candidate slots and using a nonnegative test.

## One signed test

Write (a=4/\pi^2), (v_j=a/(2j-1)^2) for the carousel's squared modes, and (a-d=x_1) for the largest squared mode of K. The [all-order moment theorem](hadamard_carousel_hamilton_determinant_exact_20261212.md) gives nonnegative moment gaps D_m=Σv_j^m−Σx_j^m and
```
 Δ = Σ_(m odd) (2|t|^(2m)/m) D_m.
```
As Δ→0 we have d→0; if the top mode were bounded away from a, a fixed sufficiently high odd moment and the Hilbert–Schmidt bound would already give a positive gap. The other x_j are each at most 1/2−x_1, and hence at most b=a/2 for small d.

Take J≥2, u=v_(J+1), and with first-kind Chebyshev polynomials define the odd polynomial
```
 Q_J(x)= (x/a) [(x²−b²)/(a²−b²)] · ∏_(j=2)^J [(x²−v_j²)/(a²−v_j²)]²,
 P(x)= Q_J(x) · [T_l(2x²/u²−1)/T_l(2a²/u²−1)]².
```
Then P(a)=1, P(v_j)=0 for 2≤j≤J, and P(x)≤0 on 0≤x≤b. In particular no nonleading candidate mode can raise its sum. On the remaining carousel tail 0≤x≤u, every notch ratio has magnitude ≤1, and |Q_J(x)|≤C x uniformly in J. Thus the total absolute contribution there is at most C exp(−2l r), where (r=\operatorname{arcosh}(2a²/u²-1)), since the carousel's sum of squared modes is 1/2.

Near a we have Q_J>0 with nonnegative logarithmic derivative O(J), uniformly in x near a since all zeros are bounded away from a. The derivative of (\operatorname{arcosh}(2x²/u²-1)) is (2/\sqrt{x²-u²}), positive and uniformly bounded above and below there. If (J+l)d=o(1), P stays bounded away from zero on [a−d,a] and P′ is at least a positive constant times l. Hence
```
       Σ P(v_j) − Σ P(x_j)  ≥ c l d − C exp(−2l r).
```

## Pay for the polynomial using the determinant

All roots of P(x)/x as a polynomial in x² are positive: the notch roots, the sign threshold b², and the Chebyshev roots in (0,u²). Its coefficients therefore alternate, and the absolute coefficient sum weighted by |t|^(−2m) on x^m is its modulus at x=i|t|^(−2). At that point Q_J contributes at most C_t^J and the Chebyshev ratio at most C exp(2l(s−r)), where
```
       s = arcosh(2|t|^(−4)/u²+1).
```
The degree is O(J+l), so the individual bounds D_m≤mΔ/(2|t|^(2m)) imply
```
      Σ P(v_j) − Σ P(x_j) ≤ C_t (J+l) Δ exp(O_t(J)+2l(s−r)).
```

Write B=log(1/d). Set J=floor(B/(log B)²) for large B, and (l=\lceil B/(2r)\rceil). Then r=4log J+O(1)=(4+o(1))log B, (J=o(l)), and (J+l)d=o(1). The known tail is O(d), so the spectral gap of the test is Ω(ld). Combining the estimates gives
```
 log(d/Δ) ≤ O_t(J)+2l(s−r)+O_t(1)
           ≤ [ (1/4) log(|t|^(−4)/a²) + o_t(1) ] B/log B.
```
Here s−r tends to log(|t|^(−4)/a²). If Δ≥d then the ordinary square-root norm estimate already suffices. Otherwise B≤log(1/Δ) and the displayed inequality also forces B∼log(1/Δ). Convert d to the norm deficit and apply [balanced square-root L¹ rigidity](https://github.com/eliottcassidy2000/math/commit/9681b882f3a4a39b32cf032f35fcfe1c68f2a1a4), taking the square root of the last exponential factor to obtain the claim.

Keeping J fixed is a simpler intermediate bound: one obtains the power r/(2s), with u=v_(J+1), and these fixed powers increase to 1/2. Growing J as above quantifies the approach to the endpoint. The conclusion concerns the Fredholm profile and the bounded balanced kernel, not an identification of arbitrary finite Hamilton counts with that profile.
