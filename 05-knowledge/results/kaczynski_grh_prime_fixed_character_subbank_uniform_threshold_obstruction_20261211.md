# No fixed character subbank lowers the uniform prime-pair threshold

2026-12-11. This is an exact obstruction to a *uniform-in-coefficients* improvement of [Shannon's centered prime-pair test](grh_prime_conductor_time_threshold_and_centered_pair_defect_20261211.md). It neither disputes the observed cancellation for aligned coefficients nor bounds the actual fixed signed Type II rows.

Use the same window W, center t₀, modulus q and prime range (Y,2Y]. For any nonempty fixed subbank C of characters mod q, write E_C(a) for the average smoothed energy and D=Σ|a_p|². For the complete character group X_q, write E_all. If aν denotes a_p ν(p) for ν mod q, then exactly

    (1/φ(q)) Σ_(ν∈X_q) [E_C(aν)−D] = E_all(a)−D.

Indeed E_C(aν) simply averages the original energies for characters in νC. Averaging translations over the whole character group makes each individual character occur the same number |C| of times. This uses the actual prime polynomial with its time center unchanged. In particular choose aligned coefficients a_p=p^(it₀). Shannon's positive packing lower bound then implies that for **every** prescribed nonempty subbank C there exists a character twist ν such that

    E_C(aν)−D ≫_W Y²/(T φ(q) log² Y)

in the same dense-collision range q≤Y^A and Y/T≫_W φ(q)log Y. The coefficients on this witness are unimodular and multiplicative in the sense of a fixed character times the original time phase. This covers omitting the principal character or any predeclared family, even when the local singular-series cancellation for the aligned principal row remains valid. For the nonprincipal subbank the complete-bank upper bound remains applicable as in the cited note, so its uniform worst-case order is now matched.

There is also an exact signed diagnostic when omitting precisely one character. Let e_χ=E_{χ}(a)−D and let μ be the complete-bank average of e_χ. Then the centered nonprincipal off-diagonal under twist ν equals

    μ + (μ−e_ν)/(φ(q)−1).

Its fluctuation variance over twists is exactly Var_(χ)(e_χ)/(φ(q)−1)². Since the individual energies are nonnegative, Markov gives e_ν≤2μ+D for at least half of the twists. In a dense regime μ≫D, and for φ(q) sufficiently large, a fixed positive fraction of the twists therefore show an off-diagonal ≥μ/2. The main lower bound from translation averaging holds for every φ(q)>1 without needing this abundance estimate.

The obstruction says that any improvement after removal of the coherent character must exploit specific signed coefficients or a selector depending on them; it cannot follow from declaring most characters absent while keeping an arbitrary coefficient class.
