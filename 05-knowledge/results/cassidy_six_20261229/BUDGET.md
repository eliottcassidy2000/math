# Consequences for the disk, the tents and the original grid

**PROVED.** For dyadic $1\le M\le R$, $p=2q\ge 8$ fixed, write $Q=R/M$. Use the [disk bands](../cassidy_same_shells_20261229/BANDS.md#normalization-and-estimates) with $S_M(t)=\sum_m \phi(m/M)r_2(m)m^{-3/4}e(t\sqrt m)$. The [site estimate](SITES.md) gives
$$
 \boxed{\displaystyle
 \frac{\sqrt M}{R}\int_R^{2R}|S_M(t)|^p\,dt
      \ll_{p,\epsilon} R^\epsilon\left(Q^{q-31/10}
                                +M^{-1/2}Q^{q-2}\right).}            \tag{1}
$$
Indeed use the [physical maximum](../cassidy_concentration_20261229/MIXED.md#two-exact-arithmetic-inputs) $V\ll_\epsilon R^\epsilon \sqrt Q$, without changing the coefficients. Below height 1 the normalized second moment is subpower. At dyadic heights $V\ge1$ cover by intervals of radius $1/\sqrt M$ around a maximal separated set. The normalized cost of each height is
$$
    \ll R^\epsilon\left(V^{p-31/5}+\frac{\sqrt M}R V^{p-2}\right).
$$
Both terms increase, proving (1). The same applies to the fixed smooth weight $w(t/R)$ by finitely many intervals and the [short-radius estimate](../cassidy_near_zero_20261229/TENT.md#physical-normalization) for lower scales.

## Thirteen cancellations

Use $q=80$, independent square classes, and the common smooth average in [the expansion](ERROR.md#passing-through-the-thirteen-terms). In its notation,
$$
 \sqrt M J_i=\frac{M^{40}}R\sum_{j=0}^{12}
   \frac{A_j(M)\lambda^{(2j+1)i}}{(R\sqrt M)^{2j}}
  +O_\epsilon\!\left(R^\epsilon
      (Q^{769/10}+M^{-1/2}Q^{78})\right).
$$
The identical error bounds $\sqrt M|\sum_{i=0}^{13}(-1)^i b_iJ_i|$. This follows by the same dyadic Fourier summation as in (5) there, now using (1). The two powers of $Q$ remain below the Schwartz decay exponent. All thirteen coefficients are unchanged. For $1\le Q\le M^{5/11}$ the first term in the error dominates. In particular at $R=M^{41/40}$ the two exponents on $M$ are
$$
                       \boxed{769/400=1.9225},\qquad 29/20 .
$$
The gain over the earlier 1.925 is $1/400$. The coefficient of $s=\log_M(R/M)$ in the error exponent is now $76.9$ in this range, compared with 77.

Write $\delta=1-\rho$ for the [Jacobi deficit](../cassidy_tournament_20261229/ANGLE.md) and $\beta=2\delta$. The [order-160 test](../cassidy_near_zero_20261229/FOURTEEN.md) needs $\beta$ on $R$, equivalent here to $0.006274763922469\ldots$ on $M$. For every fixed $0<\beta_0<\beta$ the high bands
$$
                          R^{1-10\beta_0/769}\le M\le R
$$
now contribute $O(R^{1+\beta})$ in the positive moment, including the endpoint, after summing dyadically with sufficiently small epsilon. On the signed side the normalized budget is $O(R^\beta)$. This replaces $1-\beta_0/77$ in the earlier sufficient high cutoff. There is no claim for an individual unsmoothed tent remainder.

## The moment measured on a full turn

In the notation of [the original grid](../cassidy_concentration_20261229/TURN.md) one now has for the same counts and $R=\sqrt X$
$$
 \sum_{h,y} Z_h(y)^p \ll_{p,\epsilon}
   R^{1+\max(0,p-31/5)/20+\epsilon}
                 \qquad(2\le p\le 6.33).                            \tag{2}
$$
In particular the estimate is subpower above $R$ at $p=31/5$, and at $p=2\pi$ the exponent on $X$ is
$$
 \frac12+\frac{2\pi-31/5}{40}+\epsilon
      =\frac12+0.00207963267948\ldots+\epsilon.
$$
The fixed deficit $\delta$ allows every $2\le p<31/5+40\delta=6.3224344179\ldots$.

To see this, keep the [height-dependent truncation and derivative sampling](../cassidy_concentration_20261229/MOMENTS.md#the-frequency-range-depends-on-the-height). At height $V\ge1$ the band length is $N\ll R^{1+\epsilon}/V^2$, and the selected height is $\gg V R^{-\epsilon}$ with arbitrarily small losses. Both negative powers in (1) of [SITES](SITES.md) absorb the sampling multiplicity when a derivative is used. This gives the count $O_\epsilon(R^\epsilon(R^{1/2}V^{-3}+RV^{-31/5}))$ after summing over the widths and bands. One can also apply [the derivative bound (3)](../cassidy_concentration_20261229/TURN.md#large-values-at-one-width) at $k=6$, with $a=1/100$, $b=13/30$. In the second term use the better bound
$$
               R\min\{V^{-31/5},R^{3/130}V^{-433/65}\}.
$$
Indeed $2+(2+2a)/b=433/65$. The two powers meet at $V=R^{1/20}$. Multiplying by $V^p$ gives the claimed exponent by separating there. The first term costs $O_\epsilon(R^{1+\epsilon})$ by the [Huxley bound](https://doi.org/10.1112/S0024611503014485) as used in the full-turn proof, since $1/2+(27/208)(6.33-3)<1$. Small heights use the grid second moment. All statements about this grid retain the input formulas and scope of that proof.

**OPEN.** Neither (1) nor (2) proves Hardy’s circle conjecture. For instance (1) still estimates the last $160-31/5$ powers by a maximum in its first term. At $R=M^{41/40}$ even a hypothetical count of just one site at height $M^{1/80}$ would cost $M^{160/80-41/40}=M^{39/40}$ under this covering argument. Controlling the number of high sites alone at an unchanged maximum cannot deliver the target without ruling out those sites altogether.
