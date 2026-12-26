# The min-lift Haar deficit and almost-every-parent pressure at the true geometric parameter

The [finite maximum-bank Haar gap](https://github.com/eliottcassidy2000/math/commit/8db68ae5a2adee72b882f10a9b7bb4a92ac4adad) has an exact lower-bank counterpart. At ordinary Syracuse z=1/2, a separate argument using Tao's **fine-scale mixing in total variation** proves the pointwise pressure is exactly 1/3 for Haar-almost every 3-adic unit parent. This leaves untouched the fixed positive-integer root, the rarest cylinder, and Collatz convergence.

Use G=Z₃^×, normalized Haar m, T_z as in the previous note, ρ_H=z/[3(1−z)] and P=T_z/ρ_H. Let σ_k(z) be the supremum of ratios σ for which some positive function f constant modulo 3^k satisfies T_z f≥σ f at every actual 3-adic lift. This is the lower/min-lift counterpart, not the max-lift operator.

## Quantitative strict lower-bank deficit

For C=(1+z)/(1−z) and k≥1,

    σ_k(z) ≤ ρ_H [1 − 1/(6 Σ_(i=1)^k C^i)].

At the ordinary geometric exponent z=1/2, this becomes

    σ_k(1/2) ≤ (1/3)[1 − 1/(9(3^k−1))].

No positive finite residue bank attains Haar from below either. To see this, normalize f to a probability density and let P f≥(1−ε)f. Since both are probabilities, the negative part of P f−f has mass ≤ε, and its total variation distance is ≤ε, exactly the input used in the prior digit-gap proof. The decomposition P=B I_* with I(u)=1+3u and B=(1−z)R(Id−zR)^−1 gives ||B^−1||≤C; conditioning at mod3^j shifts by one digit across I for j≥2. At j=1 the I-image omits one of three lifts over residue 1, so its distance from its mod3 average is at least 1/3. Writing D_j=||f−E_j f|| gives D_k=0 and D_(j−1)≤C(D_j+2ε), then 1/3≤C(D₁+2ε). The displayed bound follows by descending. This proof does not assume that the supremum is attained.

## Exact least-cylinder pressure

Set a^-_n=inf_w T_z^n1(w), which is positive: the geometric law has positive mass at every exponent residue and every unit parent admits an infinite legal inverse path. Positivity gives a^-_(n+l)≥a^-_n a^-_l. Therefore the limit r_-=lim (a^-_n)^(1/n)=sup (a^-_n)^(1/n) exists. For every k,
   
    (a^-_k)^(1/k) ≤ σ_k ≤ r_-.

Indeed if λ^k≤a^-_k, the function f=Σ_(j=0)^(k−1)λ^(−j)T_z^j1 is positive and locally constant mod3^k; telescoping gives T_z f≥λ f. Conversely any positive finite bank subsolution bounds T_z^n1 from below up to a positive constant. Thus σ_k→r_-. This independently agrees with the finite-horizon lower-bank argument and does not identify this limit with the max spectral radius.

Let ν_z be the stationary probability of u→2^(−e)(3u+1), e geometric with mass (1−z)z^(e−1); its construction and uniqueness follow from the common 3-adic contraction. Let b_n=min_(w∈G) ν_z(w+3^n Z₃), over unit cells only. At depth n+1 the law P^n m and ν_z are uniformly comparable, since the n-step composition only uses the initial residue modulo 3, and stationary odds/even exponents give that residue masses z/(1+z),1/(1+z), compared to 1/2,1/2 for Haar. Thus for all unit w,

    T_z^n1(w) ≍_z ρ_H^n · [ν_z(w+3^(n+1)Z₃)/m(w+3^(n+1)Z₃)].

It follows that r_-=[z/(1−z)]lim b_n^(1/n), the rarest **unit** cylinder pressure. This limit exists since the finite-bank norm has a limit and b_(n+1) is comparable to the minimum in the displayed formula. Contrast the [max-cylinder limit](https://github.com/eliottcassidy2000/each-problem/commit/ac28521c840745ced1439fcd962decc605f65ad6): it uses the heaviest unit cylinder instead. Rarest unit cylinder control at z=1/2 would settle the positive-root pressure equality, in conjunction with the [physical forward-bound uniqueness argument](https://github.com/eliottcassidy2000/math/commit/7d481bd3ffc470fadca14e0ec63a89ba356410e6), independently of the stronger and still open forward Collatz conjecture.

## Almost every 3-adic parent has exact pressure 1/3 at z=1/2

Here one can use a different, rigorous analytic input. At z=1/2, Terence Tao's [Proposition 1.14, equations (1.26)–(1.27), Forum of Mathematics Pi (2022)](https://doi.org/10.1017/fmp.2022.8) gives for every A>0 the oscillation of the stationary depth-n law relative to its mod3^m conditional average bounded by O_A(m^−A), uniformly for n≥m. This is an L¹/TV statement, not an L∞ bound. The coherent finite laws therefore have densities f_n relative to m (unit Haar) with

    ||f_n−f_m||_1 ≪_A m^(−A),  n≥m.

Their L¹ limit f is a probability density of ν_(1/2) with respect to m. Conditional averaging yields E_n f=f_n and these martingale approximations converge to f m-almost everywhere by the martingale convergence theorem. We next prove f>0 m-almost everywhere rather than merely nonnegative.

The stationary equation is ν=B I_*ν. The pushforward I_*ν has an L¹ density g which is positive on a Haar-positive-measure set S (its integral is one). The geometric convolution B gives positive coefficient to **every** positive power of multiplication by 2^−1. Multiplication by 2 generates a dense subgroup in Z₃^×, since its order mod3^j is 2·3^(j−1); consequently the Haar-preserving rotation R is ergodic (use the Fourier characters on the finite cyclic quotients). The union of positive forward iterates R^e S, e≥1, has full Haar measure: its image is contained in itself with equal Haar measure, so it is invariant modulo null sets; ergodicity and positive measure force full measure. Since each summand in B I_*ν is nonnegative and has strictly positive coefficient, f>0 almost everywhere. Thus ν and Haar on units are equivalent as measure classes. This argument uses absolute continuity at z=1/2, not a claim that the measure is uniform; it gives no uniform lower bound on f.

The comparison from the previous section now implies that for Haar-almost every unit w,

    lim_(n→∞) (T_(1/2)^n1(w))^(1/n) = 1/3,

because the finite cylinder density converges to a positive finite f(w), and comparability constants vanish upon nth roots. Likewise ν_(1/2) almost every unit has local ternary dimension exactly one. For any fixed unit parent rate, this pointwise typicality is neither the uniform maximum nor the uniform minimum. The exact 3-adic fixed point -1 gives pressure≥1/2, so exceptional points genuinely occur. The positive integer root 1 is countable and Haar-null; it cannot be declared typical by this argument. Similarly equivalence of measures does not rule out extremely small cylinder density at that particular root.

A useful corollary: for every ε>0 there are δ>0 and n₀ such that at each n≥n₀ all but ε of the unit cells (uniform counting fraction) satisfy ν_(1/2)(cell)≥δ m(cell). Indeed f_n→f in L¹ and f>0 a.e.; choose δ so the set f<2δ has small Haar mass, then use Markov on |f_n−f|.

## The exceptional set and actual positive integers

For each z, the geometric-convolution identity also gives T_z^n1(w)≥ z T_z^n1(2w) (n≥1), by dropping the nonnegative first-source term in the shift-resolvent. Thus both lower and upper pointwise exponential pressure are nonincreasing along successive multiplication-by-2 rotations. In particular if the actual root has sub-Haar upper pressure, all its positive-power-of-two multiples have sub-Haar upper pressure in this 3-adic operator, a dense countable set of exceptional units. Density is not measure or continuity here; the implication does not contradict the almost-everywhere equality just proved. This is the precise reason why the fine-scale mixing argument cannot, by itself, prove the lower/min-bank limit equals1/3 or the physical integer-root equality.

The [Dec 11 exact block-norm archive](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/ramanujan_collatz_uniform_ternary_cylinders_exact_block_norm_20261211.md) distinguishes the worst cylinder from averaged energy in a different ordinary-clock law. The [root Dirichlet criterion](https://github.com/eliottcassidy2000/each-problem/commit/62d75990eafe97f50ecefcdad6e65f515c1804d2) makes the fixed integer root issue consequential: strict pressure below 1/3 would force finite harmonic mass of all ancestors. The current almost-everywhere theorem is for the geometric model on 3-adic units, not such a pressure exclusion. The new finite min deficit and a.e. pressure give distinct quantitative and measure-theoretic boundaries without confusing them.
