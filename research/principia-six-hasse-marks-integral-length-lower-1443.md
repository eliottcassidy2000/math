# Six Hasse marks require at least 1,443 digits

The [five-mark witness](https://github.com/eliottcassidy2000/math/blob/4aaeeec80fd22346a2a05bb82b9b121328d0b151/research/principia-five-hasse-marks-exact-length-887.md) closes length 887. At six marks the [all-order resonance theorem](https://github.com/eliottcassidy2000/math/blob/b9b8e23a4b9c5b5058ffd1ffcde828ba87657307/research/principia-all-hasse-marks-exact-resonance.md) gives the critical moment q=205169369, digit cap D=410338738, and terminal carry b=24137569 up to sign, since the boundary is a nonzero multiple of 17^6 and the cap forces |b|<2*17^6. Length 1442 is impossible, and a shorter word would pad to length 1442 on the zero boundary without affecting the vanishing moments. No witness at 1443 is proved.

Use reverse-ordered carries y_0=b,y_L=0 and e_j=81y_j−64y_(j+1). The weighted sum on w_j=(64/81)^j/81 is b. Subtract its degree-five interpolant through the named positions (71,271,560,881,1170,1370). The six zero moments ensure this replacement has not changed the sum. For j<71, all internal carry coefficients and the closing coefficient have the sign that makes the integer lower envelope an upper bound. For later digits use the box bound. The resulting shortfall from b is strictly between 0.004013 and 0.004014.

```python
from fractions import Fraction as F
from math import prod
L,b,D=1442,17**6,17**7+65
V=(71,271,560,881,1170,1370)
w=[F(64,81)**j/81 for j in range(L)]
R=[w[j]-sum(w[k]*prod(F(j-t,k-t) for t in V if t!=k)
            for k in V) for j in range(L)]
assert R[70]>0 and all(81*R[j]<=64*R[j-1] for j in range(1,71))
g,U=b,0
for j in range(71):
    h=max(-(D//17),-((D-81*g)//64))
    U+=R[j]*(81*g-64*h)
    g=h
U+=D*sum(map(abs,R[71:]))
assert F(-4014,10**6)<U-b<F(-4013,10**6)
```

Three archive leads for going beyond the bound: the [two-axis Zeckendorf carry](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/zeckendorf_ferrers_ternary_double_carry_20261208/README.md) suggests tracking terminal residue and polynomial moments separately; the [Young-lattice diagram space](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/integer_decomposition_geometry_20261203/FERRERS.md) suggests pricing edits by the boundary they move rather than their total area, here the two incident digit bounds; the [Collatz–Paley label atlas](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/collatz_label_map_paley_snarks_20261001.md) is a reminder to lift formal moves to exact admissible digits. These are construction lenses, not additional proof assumptions. This is still a problem about unrestricted words, not Principia's pinned phase.
