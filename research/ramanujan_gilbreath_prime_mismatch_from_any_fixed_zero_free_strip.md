# A fixed zero-free strip suffices for a power-scale prime mismatch

Let χ be the nonprincipal character modulo 4 and Θ=sup Re ρ for L(s,χ). Assume only **Θ<1**, not attainment of Θ, RH, or a gap below the rightmost zero. Then for each fixed A>4/3 the anchored half-gap parity tape disagrees with any shift P within O_(χ,A)(P^A) places. Consequently the [height-five timing restriction](https://github.com/eliottcassidy2000/math/blob/7a1b4db1d2cfa2ef68979b90430b6214f276d9a6/research/ramanujan_gilbreath_height_five_white_blackout_short_intervals.md) rules out every sufficiently late height-five arrival under this assumption: choose A<12/7, and then θ>7/12 with Aθ<1. This is conditional on a fixed strip. A classical shrinking zero-free region does not imply Θ<1.

The sharper linear bound under an [attained spectral edge](https://github.com/eliottcassidy2000/math/blob/da949a281e180b558f01c11d0715e067497789a8/research/ramanujan_gilbreath_rightmost_zero_attainment_linear_mismatch.md) uses persistent mass on every fixed logarithmic window. Here a Gaussian of width proportional to the square root of the log height targets one fixed zero over a **longer** logarithmic window. It need not attain the edge. At nearby ordinates we kill competing zeros with a polynomial, so no zero-spacing hypothesis is needed.

## 1. A periodic prefix gives a genuine power saving in its middle

Use the local L² upper bound in §1 of the attained-edge proof at normalization Θ. Only the *upper* part is used: the smoothed unit-bin cross-term bound is unchanged without attainment. It gives, by the same elementary Brun–Titchmarsh thickening at H=x^(1/3), for S(n) the sum of the first n odd-prime χ labels,

    sum_(n≤U) |S(n)|² ≪ U^(2Θ+1)(log(2U))^(2Θ−2).               (1)

For this step one may bound all prime-power terms by O(x^(1/2) log²x) when Θ>1/2, which suffices after normalization; for Θ=1/2 the square term normalized precisely is bounded by the PNT. The case Θ=1/2 is already covered by the [linear RH result](https://github.com/eliottcassidy2000/math/blob/17e3608a26faafc13c4d423cc9b1b8736ad96faa/research/gilbreath_mod4_rh_linear_dyadic_mismatch_20261214.md), so assume 1/2<Θ<1 below.

If the half-gap tape repeats by P, the labels repeat by Q=2P. Suppose that this holds through rank N=floor(Q^A), multiplying the assumed half-gap overlap by a fixed constant if necessary. Put m=S(Q)/Q and R(r)=S(r)−mr for 0≤r≤Q. Comparing two long rank intervals separated by a multiple of Q of order N shows

    |m| ≪ N^(Θ−1),        sum_(r≤Q) |R(r)|² ≪ Q^(2Θ+1).

Indeed, S(n+D)−S(n)=Dm has that constant value for D≤n<2D with D=Q floor(N/(4Q)); apply (1). The residual has consecutive changes of magnitude ≤2 and is zero at both endpoints. If its maximum magnitude is L then at least a constant times L neighboring ranks have magnitude at least L/2 (or L is bounded). Thus max|R|≪Q^((2Θ+1)/3). This discrete extremum estimate replaces the reverse short-interval transfer.

Choose constants a0,a1,a2 with (2Θ+1)/(3Θ)<a0<a1<a2<A, possible since (2Θ+1)/(3Θ)≤4/3. For Q^a0≤x≤Q^a2, the actual prime ranks are of order x/log x and below N. Put Aχ(x)=sum_(p≤x)χ(p). The two terms in S(n)=mn+R(n mod Q) satisfy

    |Aχ(x)| ≪ x N^(Θ−1) + Q^((2Θ+1)/3) ≪ x^(Θ−η0)

with some fixed η0>0: savings are available in both powers because of the two strict inequalities bracketing a0,a2. Partial summation gives |θχ(x)|≪x^(Θ−η1) for Q^a1≤x≤Q^a2, where θχ is the prime log-weighted race and η1>0. For the historical integral from 2 to Q^a0, use the rough local L² for Aχ at normalization Θ, by summing geometric numerical intervals, to bound its contribution by O(Q^(a0 Θ)) up to logarithms. The strict gap a1>a0 absorbs it. For the remaining integral and boundary term use the pointwise power saving just obtained and absorb logarithms into a smaller η1. Thus **on an entire log interval proportional to log Q** the prime race is smaller than x^Θ by a fixed power.

## 2. A Gaussian test prohibits that power saving on such an interval

Set y=(a1+a2)log Q/2. Choose r>0 fixed so y+w stays in the above log interval whenever |w|≤r y. Choose a small λ>0 in terms of r and η1 (λ<1 suffices for the zero comparisons below; choose, for example, λ<r²/100 as well). Pick a nontrivial zero ρ0=β0+iγ0 with

    0≤Θ−β0<min(η1/4, λ/16, r²/(100λ)),     β0>1/2.

By the definition of the supremum this can always be done. At that fixed ordinate there might be several zeros; choose the rightmost there if desired. Let L(z) be the polynomial with roots z=ρ−ρ0 for every distinct zero other than ρ0 with |Im ρ−γ0|<1. There are only finitely many, including any others at the same ordinate, and L(0)≠0. All constants and the degree of L may depend on the chosen zero but not on Q.

Let g_y be the mass-one Gaussian of variance λy. Apply L(−d/dw) to g_y to form k_y. Its transform at z is L(z)exp(λyz²/2). Consider

    T_y = integral k_y(w) exp(−ρ0(y+w)) ψχ(exp(y+w)) dw ,

where ψχ is the von Mangoldt weighted race (zero at exp(y+w)<2). This test extracts the chosen zero. Indeed the explicit formula ([Rubinstein–Sarnak §2](https://personal.math.ubc.ca/~gerg/teaching/592-Fall2018/papers/1994.Rubinstein.pdf#page=6)) sends each zero term to

    − exp((ρ−ρ0)y) L(ρ−ρ0) exp(λy(ρ−ρ0)²/2) / ρ.

The ρ0 term is −mult(ρ0)L(0)/ρ0, nonzero and independent of y. Other nearby ordinates vanish. For the rest write d=Re(ρ−ρ0), Δ=Im(ρ−ρ0), with |Δ|≥1. If d≤0 then d+λd²/2≤0; if d>0 then d+λd²/2≤2(Θ−β0)<λ/8. In either case the real exponent is at most −λΔ²/4. The Gaussian decay and unit-bin zero count remove the entire remaining sum, even after the fixed polynomial. There is no assumption on zero separation.

For precision about the unbounded test, use the distributional explicit formula on y+w≥2, where fixed remainders are at most polynomial in y+w after removing the zero terms. Extend the zero series to all real y+w for the evaluation of its Gaussian transform. On negative or bounded y+w the extension is harmless: the unit-bin local L² estimate with normalized real factors bounds growth by O(exp(O(|y+w|))) (one can take exponent 1 for negative translates), and the Gaussian at w≈−y has exponentially small contribution for the chosen λ. The same control for positive translates (with Θ scaling) justifies the limit of truncations in the zero series. Derivatives in the fixed k_y multiply the Gaussian by a fixed-degree polynomial in w/(λy) and (λy)^−1, and do not change any exponential saving. Thus T_y tends to the nonzero coefficient.

On the other hand the periodic-prefix power saving implies T_y→0. For |w|≤r y, the bound for θχ at exponent Θ−η1 gives e^(−β0(y+w))|θχ(exp(y+w))|≪exp(−c y). The prime-power difference from ψχ is similarly exponentially small there since β0>1/2. For |w|>r y, the rough local L² upper bound for exp(−Θu)ψχ(exp u) gives a Gaussian tail with exponent

    (Θ−β0)y + (Θ−β0)w − w²/(2λy).

By the choices of λ and Θ−β0 this has a negative linear-in-y margin on that tail, absorbing the fixed polynomial and the sum over unit intervals. Small or negative u are harmless as above. Contradiction.

For bounded shifts an infinite periodic tape would have mean-zero prime labels by PNT in mod-4 classes. Bounded S(n) would force the same Gaussian test to vanish, contradicting the extracted zero. Enlarge the constant to cover these shifts. This proves the claim.

**Scope of the bridge.** Replace the persistent edge coefficient by a single isolated-frequency test on polynomially separated scales. Weaker spectral input (fixed Re ρ bound strictly below 1, with possibly no rightmost zero) buys a weaker power instead of linearity, but it stays below the 12/7 threshold needed at height five. The open endpoint is Θ=1; the rank drift suppression N^(Θ−1) supplies no decay there. This result does not determine Θ, and is not a statement about GRH for other characters.
