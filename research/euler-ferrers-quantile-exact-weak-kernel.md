# An exact weak kernel for the Cantor transport jump expansion

The [second weak jump term](https://github.com/eliottcassidy2000/math/blob/3dcb2bb9e2b7596e03dda0b53fd458e733cbd4f7/research/weil-ferrers-quantile-phase-averaged-jump-measures.md) has an exact integral representation that also retains the interaction of the two small scales. Use δ=3^(-n), λ=(3/8)^n, and the previous rescaled remainder F_n. For a test φ smoothly supported inside (1/3,1), put q=Q(x), B=1+2δx. For all sufficiently large n one has the exact formula
```
∫ φ F_n = 4 ∫ dx ∫_0^[qB/(4+6qδλ)]
     φ(x−3λw) [q/8 − w/(2(B−6δλw))] dw.
```
All x may be restricted to one fixed compact subinterval of (1/3,1). This is the change of variables x=v+3λw in the known positive-part integral; solve the rational inequality for w. No expansion of the discontinuous quantile is necessary.

With Q kept fixed rather than differentiated pointwise, Taylor expansion of this kernel gives
```
∫ φ F_n =
  ∫ φ(1+2δx) Q²/16
  + λ/64 ∫ φ d(Q³)
  + 3λ²/1024 ∫ φ'' Q⁴
  + δλ/16 ∫ xφ d(Q³)
  − 9λ³/20480 ∫ φ''' Q⁵
  + o(λ³).
```
The mixed δλ term sits strictly between λ² and λ³, because λ²=o(δ) and δ=o(λ). It is another weighted cubic jump measure, whereas the pure λ³ term uses the third distributional derivative of Q⁵.

For the proof expand the bracket first around zero δλ, keeping B fixed. The slope correction is −3δλ w²/B². Moving the upper endpoint back to qB/4 costs O((δλ)²), because the unperturbed bracket vanishes there. Thus the slope correction integrated with the factor four contributes −δλ ∫φ Q³/16 up to o(λ³). For the unperturbed bracket the useful moments are
```
∫_0^(qB/4) w^j [q/8−w/(2B)] dw
    = (q/8)(qB/4)^(j+1)/[(j+1)(j+2)].
```
Expand φ(x−3λw) through j=3. The j=0 term is exactly the displayed baseline; the j=1 term is −λ∫φ' B² Q³/64. Its δ-linear part combines with the slope correction to give −δλ∫(xφ)'Q³/16, as asserted. In the j=2,3 terms replace B by one: δλ²=o(λ³), and δ²λ=o(λ³) also controls the unused part of B². This is an interior weak transport expansion in the synthetic budget model; the wrap seam is not included.
