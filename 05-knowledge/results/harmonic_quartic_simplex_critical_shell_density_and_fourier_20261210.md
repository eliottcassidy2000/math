# Exact mass, not just support, on quartic simplex shells

December 10, 2026. [Shannon's exact two-slot shell image](quartic_simplex_two_sum_exact_padic_shell_image_20261210.md) and the earlier [occupied quadratic norm chart](harmonic_prime_power_simplex_occupied_quadratic_norm_chart_20261210.md) identify the values that can occur. They also give a distribution theorem once the change of variables is shown to preserve Haar measure. The split characters produce unbounded density near the lifted critical values; nonsplit characters produce bounded even-valuation shells.

Use Shannon's notation p≥7, P=p^a, G(u)=384 binom(P(u+5)/2−1,5P−1), F(u)=(u²−1)(u²−9). Take u,v independently uniform in Z_p (the occupied branch). All critical residues of F are simple critical points: they are 0 and, when 5 is a square, ±√5. Write T for their unique lifts t with G'(t)=0, C_t=G(t), and λ_t=G''(t)/2. For b∈F_p let R_b count the ordered residue pairs (i,j) with F(i)+F(j)=b and at least one derivative nonzero.

For Haar-almost every x∈Z_p, the density of G(u)+G(v), relative to target Haar measure, is
    R_(x mod p)/p
      + Σ_(t,s∈T) 1_(x≡C_t+C_s mod p²) h_(t,s)(v_p(x−C_t−C_s)−2),
where k≥0 and
    h_(t,s)(k) = (1−1/p)(k+1)          if −λ_s/λ_t is a square mod p;
               = (1+1/p) 1_(k even)   otherwise.
The values at the finitely many exact centers are immaterial. The regular part is flat across its entire residue class, and each critical pair enters with its exact center, not merely an approximation modulo a fixed power.

## Proof and absolute weights

On a regular residue disc, G gives a bijective isometry after input and output are both rescaled by p: coefficientwise reduction of that rescaled map is affine with unit derivative. Hensel lifting makes it a bijection at every finite depth, hence it preserves normalized Haar measure. This argument is uniform after conditioning on the other input. A residue pair weighs p^−2 and its regular output is uniform on a class of measure p^−1, giving density 1/p per regular pair.

For a critical disc t+pZ_p, Shannon's map z↦z√(A(z)/λ_t) is likewise an isometric, measure-preserving bijection (it is z plus a p-divisible restricted analytic function with integral coefficients). The contribution is C_t+C_s+p² times the form λ_t z²+λ_s w² on independent uniform inputs. The factors p^−2 of input measure and p² from rescaling target density cancel.

In the split case an invertible linear change of integral variables yields a unit times zw. The two independent geometric valuations give probability (k+1)(1−1/p)²p^−k at valuation k. Unit multiplication makes the product uniform among the unit parts, proving h. In the nonsplit case the form is a unit times the unramified quadratic norm. Its valuation is 2 min(v_p(z),v_p(w)), and its unit parts are uniform since the norm is onto units. Thus the probability of valuation 2j is (1−p^−2)p^−2j; dividing by the measure of that shell proves the second h.

In particular the nonempty failed −1 class has four ordered critical pairs, the nonempty failed 2 class has four, and the extra 4 mod 7 class has one. On such a class the original *unconditioned* input pair (X,Y uniform in Z_p²) cannot have an unoccupied input, so multiply the conditional formula by P^−2. The total sampled mass of the class is exactly m/(p²P²) for m=4 or 1. The support nevertheless takes only 1/(p+1) of target-class Haar measure. The relative shell weights within that sampled mass are (1−p^−2)p^−2j, including at p=7. This separates two senses of “local distribution.”

## High-conductor readout

Let e_n(z)=exp(2πi(z mod p^n)/p^n), take c∈Z_p^×, and put
    Q_m(h)=p^−m Σ_(w mod p^m) e_m(hw²), Q_0=1.
For n≥2 the occupied one-slot Fourier transform is exactly
    p^−1 Σ_(t∈T) e_n(c C_t) Q_(n−2)(cλ_t).
Regular discs integrate to zero at those conductors. The two-slot transform is its square. This retains the complete phase of each marked critical value; the unsigned amplitude bound alone is |T|² p^−n. Indeed Q_m=p^−1 Q_(m−2) for m≥2 by summing over the highest digit, and |Q_1|=p^−1/2 by the invertible change to sum and difference in the squared Gauss sum. These formulas are exact at every a. They apply to the occupied probability law, not to a conjectural distribution of integral representations as their height grows.
