# Frozen-prefix Poisson transition near half the alphabet (scope correction)

The [first transition](https://github.com/eliottcassidy2000/math/blob/89553af3d93b19a1ebf6d4cb0c6ae615788705b0/research/poisson-growing-mean-singleton-pilot-transition.md) moves one last cut at mean near r/3. **Correction.** The calculation below solves a constrained problem only: require singleton counts below b−3. Neither high-tail pattern is optimal for the unrestricted Poisson distribution near λ=r/2. The omitted endpoint test was reversed: p₀/p_b=b!/λ^b is asymptotic to a constant times √b·(2/e)^b and tends to zero. Merging 0 and 1 frees a cell for splitting an upper pair; the former cost is o(p_b) and the latter gain is a positive multiple of p_b. See the [two-edge exchange](https://github.com/eliottcassidy2000/math/blob/11a40cd6d57cf1055785100862a107896db40405/research/poisson-growing-mean-two-edge-exchange.md).

Under the specified frozen-prefix constraint, a transition occurs locally at
```
λ_r = r/2 + 3/4 − 911/(144r) + O(r⁻²).
```
Here r is the number of allowed report symbols, b=r−1, and loss is squared-error Poisson quantization. Below the crossing, keep singleton cells through b−2, then merge b−1,b and pool [b+1,∞). Above, keep singleton cells through b−3, then merge b−2,b−1 and b,b+1 and pool [b+2,∞). This is the exact local optimizer **with that prefix frozen** in a fixed-width window around r/2+3/4 for sufficiently large r (two optima at the crossing). It is not an unrestricted phase diagram or a new urn-TV law.

## Freeze the prefix; solve a four-cell tail

Fix singleton cells below b−3 by hypothesis, leaving four cells on the tail starting at b−3. No claim that unrestricted optimization freezes this prefix is made.

For geometric reference weights 2^(−j) for j≥0, let D_k be the optimal k-cell loss in unnormalized units, and C_h the loss of the first h geometric weights in a single cell. The recursion is min_h(C_h+2^(−h)D_(k−1)). One has D_1=4. The only optimal first length for D_2 is 2 (D_2=4/3), and D_3=2/3 has first lengths 1 or 2. Then D_4=1/3 has first length 1 only. These statements follow by comparing h≤3 and using C_4>4/3 and monotonicity for all lengths ≥4. The two winning tails are therefore (1,1,2,∞) and (1,2,2,∞). All rejecting comparisons have a gap bounded away from zero in this local reference problem. The Poisson weights converge geometrically on this tail, so the comparisons and the finite large-h truncation carry to Poisson for sufficiently large r.

## Resolve the tie to two orders

For λ=r/2+s, put q_j=p_(b+j)/p_b. For bounded s,
```
q_j=2^(−j)[1 + a_j/r + (d_j+a_j²/2)/r² + O_s(poly(j)/r³)],
a_j=2s j − j(j−1)/2,     d_j=−2s²j + j(j−1)(2j−1)/12.
```
The formula covers the three negative offsets by taking reciprocal products; positive tails can be truncated at r^(1/4) before summing the expansion. The remainder beyond the truncation is geometrically small, and the same estimates also bound the derivative in s.

Let A be the first candidate above and B the second. The difference of the squared residuals from their geometric cell means (B minus A) is 1/9 at j=−2, 1/3 at −1, −1/3 at 0, −5/9 at 1, and 5−2j at j≥2. Multiplying by the first-order weight changes and summing gives
```
(B−A)/p_b = [8−(32/3)s]/r + O_s(r⁻²).
```
At s=3/4 the second coefficient for a cell with geometric mass S and mean μ is
```
Σ 2^(−j)(d_j+a_j²/2)(j−μ)²
 − [Σ 2^(−j)a_j(j−μ)]²/S.
```
For A's two non-singleton cells the coefficients are −5/54 and 639/2. For B's three they are 205/27, −1/6 and 489/2. Thus B−A at s=3/4 has second coefficient −1822/27. Solving with the negative first-order slope −32/3 gives the displayed correction −911/(144r); differentiated geometric domination gives a unique local crossing. For r=10000 the computed value of r times the normalized difference at s=3/4 is about −0.006733, consistent with −1822/(27r).
