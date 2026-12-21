# Compact genus of tournament diamond-necklace components

[Cauchy's dyadic necklace law](https://github.com/eliottcassidy2000/math/blob/f5d23e6858fbfa8eeadcf3ae5ce951cf9db02c80/research/cauchy-prime-tournament-diamond-necklaces-dyadic-period-law.md) attaches to each sign orbit of period d one degree-d diamond cover. Here is the exact compactification and branch count over C. It concerns the vertex-transitive prime-order slice, not all of A000568.

Let p≥5 be prime, m=(p−1)/2, and H the unique subgroup of order m/d in the cyclic diamond group Δ. The compactified component is X_1(p)/H. Put e_2=2 if p=1 mod 4 and 0 otherwise; e_3=2 if p=1 mod 3 and 0 otherwise. Let g_0=1+(p+1)/12−e_2/4−e_3/3−1 be the genus of X_0(p).

The cusp stabilizers for X_1(p)→X_0(p) are trivial. For the two representatives ∞ and 0 the Γ_0(p) widths are 1 and p, and the generators already lie in Γ_1(p) (upper unit translation and its lower p-translation conjugate, respectively). Finite interior ramification is exactly the order-two or order-three stabilizer at an elliptic point of X_0(p); Γ_1(p) has no elliptic stabilizers for p≥5. For context see [Parson's modular moduli notes](https://math.stanford.edu/~conrad/vigregroup/vigre03/moduli.pdf) and [Snowden's complex modular curve calculation](https://websites.umich.edu/~asnowden/teaching/2013/679/L12.html).

In an intermediate cyclic cover the inertia is the image of its subgroup in Δ/H. The necklace's full dyadic period makes |H| odd, so **every order-two elliptic point is still ramified**. The order-three inertia survives exactly when 3 does not divide m/d. This is a full 3-part test on d, not merely the condition 3|d. Riemann–Hurwitz therefore gives
```
g(d) = 1 + d(g_0−1) + (d e_2)/4 + [3 ∤ m/d](d e_3)/3.
```
All ramifications mentioned here are in characteristic zero.

| p | Period : multiplicity | Compact genera with multiplicity |
|---:|---|---|
| 7 | 1:1, 3:1 | 0 once at each period |
| 11 | 1:1, 5:3 | 1 once at period 1, three times at period 5 |
| 13 | 2:1, 6:5 | 0 at period 2, 2 five times at period 6 |
| 17 | 8:16 | 5 sixteen times |
| 19 | 1:1, 3:1, 9:28 | 1 at periods 1 and 3, 7 twenty-eight times at period 9 |

Thus level 11 is the only prime p≥5 for which all these components have genus one. At p≥29 the base genus is already at least two by the displayed formula, and Riemann–Hurwitz precludes genus one above it. The remaining primes 5,7,11,13,17,19,23 give the stated exception (p=5 has genus zero and p=23 has base genus two). At p=11 the genus-one statement comes specifically from *no elliptic-point inertia and no cusp inertia*. Each component's pullback of the single level-11 differential is nonzero and exhausts its holomorphic differentials. At p=13 the order-three stabilizer disappears on the 2-sheet component but survives on the 6-sheet components. This is an exact modular-cover translation of necklace periods, not a claim that coefficients of a newform enumerate tournament classes.
