# Two Hasse marks require at least 94 digits at the critical moment
This sharpens [Euler's real-box exclusion through 84](https://github.com/eliottcassidy2000/math/blob/0d5b6b1f39175fd6077f14659abdc4570a470276/research/principia-two-hasse-marks-length-lower-85.md) in the public signed 81/64 model at moment 2489. No witness at 94 is proved.

Take L=93 and D=4978. A shorter witness extends to this length by padding on the zero-carry side. Write y_0=b, y_L=0 (reverse carry order), e_j=81y_j−64y_(j+1), |e_j|≤D. Divisibility from Euler's Hasse theorem gives 289|b; the carry bound |b|<D/17 makes b=289 after sign reversal. Reversing the digits preserves both marks: Σe_j=Σje_j=0. In reverse carry order b=Σ w_j e_j, with w_j=(64/81)^j/81.

Subtract the line l through (23,w_23) and (69,w_69), leaving residual coefficients r_j=w_j−l(j). This changes no total because of the two marks. For j=0..22, expand Σr_j e_j in terms of y. The coefficient of y_0 is fixed, the coefficients of y_j for j=1..22 are 81r_j−64r_(j−1)<0, and the last coefficient −64r_22 is negative. Thus inserting the pointwise lower carry envelope g[0]=289, g[j+1]=ceil((81g[j]−D)/64) bounds this contribution from above. For j=70..92 the first coefficient 81r_70 and all internal coefficients 81r_j−64r_(j−1) are positive. Use the pointwise upper carry envelope f[93]=0, f[j]=floor((D+64f[j+1])/81). The middle block is bounded by D Σ|r_j| as before. The total upper bound lies in [288.983273,288.983274), contradicting b=289.

Exact Python replay:
```python
from fractions import Fraction as F
L, D = 93, 4978
w = [F(64, 81)**j/81 for j in range(L)]
R = [w[j] - w[23] - F(j-23, 46)*(w[69]-w[23]) for j in range(L)]
c = lambda j: 81*R[j]-64*R[j-1]
assert R[22] > 0 and all(c(j)<0 for j in range(1,23))
assert R[70] > 0 and all(c(j)>0 for j in range(71,93))
g = [289]
for j in range(23):
    g.append(-((D-81*g[-1])//64))
f = [0]*(L+1)
for j in range(92,69,-1):
    f[j] = (D+64*f[j+1])//81
U = (sum(R[j]*(81*g[j]-64*g[j+1]) for j in range(23))
     + D*sum(abs(R[j]) for j in range(23,70))
     + sum(R[j]*(81*f[j]-64*f[j+1]) for j in range(70,L)))
assert F(288983273,10**6) <= U < F(288983274,10**6) < 289
```
The subtraction removes linear observables globally; integrality is used at the two end blocks in the same carry frame. Neither part alone produces this bound.
