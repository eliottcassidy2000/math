# 000107 — mix reflection parities without cross terms and surpass π/10

Cycle 174/223. Independent pure analytic mathematics. The fourth-power single sector was the best of seven tested power charts, but a controlled fifth-power even sector can cooperate with it. The resulting improvement is modest and exact.

Take o(t)=[t(1−t)]⁴(1−2t), e(t)=[t(1−t)]⁵ on [0,1], zero elsewhere, and λ=7/25. The centered Fourier transform of o is purely imaginary and that of e purely real. Thus for f=o+√λ e, |hat f|²=|hat o|²+λ|hat e|² exactly, not just an inequality. Equivalently C_f=C_o+λ C_e (reflection cancels the two cross terms). The normalized W=−C_f'/v obeys the same square derivative identity as 105.

Exact autocorrelation expansion gives
A=101/5819814, D=13/1984500,
W(v)=(1−v)^8 P(v) for 0≤v≤1,
P coefficients ascending:
(101/5819814,404/2909907,4948/14549535,−2836/14549535,−62164/24249225,−115252/24249225,−45476/10392525,−9397/4157010,−1256/2078505,−1817/41570100,14/1154725,7/4618900).

Now the last two positive coefficients prevent using Descartes alone. Take r=1907/5000, R=1/r. On v=r+(1−r)t, 0≤t≤1, degree-11 Bernstein coefficients are all negative. For reproducibility, for p_i the listed coefficients calculate q_j=Σ_(i≥j) p_i binom(i,j)r^(i−j)(1−r)^j and b_k=Σ_(j≤k) q_j binom(k,j)/binom(11,j). Exact rational arithmetic gives conservative upper bounds on 10⁸ b_k:
(−4,−5768,−16112,−33595,−61950,−106551,−175031,−278108,−430665,−653142,−973324,−1428571).
All are strictly negative. Thus W≤0 past r. This is a genuine mixed-parity sign certificate, not positive spectral mass assumed to imply physical sign automatically.

Dilation produces V=π A/(RD)=3.174319092… and ideal 1/V>.31502819. Choose c=63/200=.315, larger than π/10.

## Effective one-sided conditional Andrica
Use RH plus S_x(T)≤(63/200)T for √x/log x≤T≤√x log³x, x=p+√p, p≥4·10¹⁸. The signed physical window from 105 again has nonpositive collars outside the target interval, |w|≤A/(RD)<1.011, main >.999999. Central zero charge cV<.999911.

For the low tail, o has zero mean and |hat o(z)|≤|z|/1024, while |hat e(z)|≤∫e=1/2772. Thus |K'|≤R²u/D[(Ru/1024)²+λ/2772²]. The same HSW bound as 105 gives low cost at most
(4R²L/D)[R²(1.001/L)^5/(5·1024²)+λ(1.001/L)^3/(3·2772²)]<.000031
at L≥42, plus 24a. High |hat o|≤16/u³ as in 106, |hat e|≤6/u³ by three integrations by parts (endpoints vanish and |e'''|≤5.625). Thus high zero cost ≤(256+36λ)L/(6DR⁴(.999L³)³)<.000001. Combined zero cost <.999944, leaving >.000055 margin above the main threshold, larger than the <.000006 positive prime-power tariff and negligible trivial zeros. Verified prefix overlaps. No auxiliary zero lower bound, no assertion that RH alone proves the new premise.

## Archive bridges
* [Exact Bernstein stability transform](../05-knowledge/results/session138_stability_and_actual_contexts_20261102/stability/bernstein.py): sign on a full chamber is certified by basis coefficients, not approximate root locations.
* [Half-natural Pythagorean wedge dyadic gluing](./half-natural-pythagorean-wedge-dyadic-exchange-gluing.md): orthogonal legs sum squares without cross payment; here the two Fourier reflection parities are the exact real/imaginary legs.
* [Quadratic 2916 odd-pair triangles on four vertices](../05-knowledge/results/quadratic_2916_odd_pair_triangles_n4_20261102.md): keep both parity directions in the hourglass rather than equating their marginal forms.
* Hardy's square/pronic mask tariff and Weil's cycle excess both emphasize that the cross term must be justified, not silently dropped. Reflection here proves its exact absence.
