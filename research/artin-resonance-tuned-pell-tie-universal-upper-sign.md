# The next bracket sign at tuned Pell equality

For two cosine bins, every admissible Pell level P>3 has exactly one tuning u/h>0. At that tuning the upper x bracket strictly beats the lower in the exact free Stieltjes contact comparison, by order N⁻⁵. This does not decide integer blank counts at tuning.

Let a=u/h and A=a⁻², B=(a+1)⁻², C=(a+2)⁻², σ=A+B+C, e₂=AB+AC+BC, h₂=σ²−e₂. Here B is not the read budget. Factoring out h⁻²ʲ, the ratio of cosine moment row j to row zero in a bin with adjacent reciprocals U,V is (2j+1)! times Σ_(k=0)^j U^k V^(j−k). This follows by dividing the interval moment (U^(j+1)−V^(j+1)) by U−V. Use the two pairs (A,B) and (B,C) to evaluate the two columns of the moment matrix M. The difference of the complete quadratic sums divided by A−C is σ, that of the cubic sums is h₂, and the quadratic intercept is −e₂. Therefore
```
h² γ = 20σ;
h⁴(m₂ M⁻¹ e₀) = −120 e₂;
h⁴(m₃ M⁻¹ e₁) = 840 h₂.
```
The numerical factors are respectively 5!/3!, 5!, and 7!/3!. In the [Pell criterion](https://github.com/eliottcassidy2000/absolute-shtuka/blob/1b96f12af69b09560bbbab4748b5a1be27e53bcf/research/artin-resonance-grid-half-phase-pell-blank-criterion.md), Γ=10σ/π²; it decreases continuously and strictly from infinity to zero on a>0. Thus Γ=P−3 has a unique solution for P>3. Its aspect ratio cannot be algebraic by the [equality exclusion](https://github.com/eliottcassidy2000/math/blob/f29b7f1e31b651788f4482059cd7982e853e698a/research/artin-resonance-pell-equality-algebraic-layout-exclusion.md).

Using a₁=γ(h/2π)², substitute the three moment identities into the fourth-order secant in that note. Its coefficient becomes
```
1/16 + a₁/8 + a₁² [49/80 − (39/40)e₂/σ²].
```
Since e₂≤σ²/3, the bracket is ≥23/80 and the coefficient is strictly positive. Multiplying the secant by the order-N⁻¹ bracket width gives the asserted contact gap sign and order. It is strictly smaller than the O(N⁻⁴) normalized rounding budget, so it cannot on its own resolve the integer constrained design.