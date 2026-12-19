# A new strip row can improve the global optimum without an improving first variation

Use the centered saturated slope intervals from the [fixed-strip program](./absolute-shtuka-projective-thin-saturated-interval-program.md). For old positive masses w_k of total one, let E be their normalized log-determinant energy and L_k=w_k/φ(k) their slope widths. Define
```
B = Σ w_k log(k L_k) − 1 − log 2.
```
For a new level j, move mass ε from the old rows proportionally into that row. The threshold below separates genuine first-order activation from a finite jump.

**Derivation.** Shrinking all old widths by the factor 1−ε leaves their conditional shape intact and adds log(1−ε) to their conditional energy, hence their contribution is (1−ε)²[E+log(1−ε)]. The new-to-old kernel averaged over the old interval, evaluated at slope zero, is log(j k L_k)−1−log 2. The potential of a uniform interval is even and twice differentiable near its center. Averaging over the width ε/φ(j) therefore changes its centered evaluation by O(ε²); shrinking the old widths adds log(1−ε) to the centered value. The cross contribution is thus 2ε(1−ε)[log j+B+log(1−ε)+O(ε²)]. Finally the diagonal new-row term is ε²[log ε+log(j²/φ(j))−3/2]. In the linear coefficient the old-width shrink contributes an additional −ε. Thus
```
E_new = E + 2ε(log j+B−E−1/2) + ε² log ε + O(ε²).
```
The threshold is j≤exp(E+1/2−B). The −1/2 inside the parentheses is the cost of changing the old intervals, not the interaction with the new row.

At the [first-two-row optimum](./absolute-shtuka-projective-fixed-strip-two-row-optimum.md), (w_1,w_2)=(2/3,1/3), B=−1−log 3 and E=−3/2+(2/3)log 2−(1/2)log 3. Thus the cutoff is 2^(2/3)√3≈2.74946. Every new integer level j≥3 has a strictly *positive* derivative. At this old profile the derivative in the two-row face vanishes, so the conclusion holds for any direction of first-order single-row activation, not merely proportional ones.

Nevertheless the explicit three-row mass packet (1/2,1/4,1/4) has E<−1.61, strictly below −1.587208. Evaluate from
```
F(x)=x²(log|x|−3/2)/2, F(0)=0,
E(w)=2 Σ w_i log i +
     2 Σ φ(i)φ(j)[F((L_i+L_j)/2)−F((L_i−L_j)/2)].
```
So activation across this seam requires a finite jump. A search that adds rows only where the first variation is negative can stop too early even at the first three-row comparison. This is a statement about the strip mass optimization, not about a new bound for the arithmetic height.
