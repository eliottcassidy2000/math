# Which critical shell directions fool both histograms?

The [critical shell slice law](littlewood-gilbreath-multiprime-critical-shell-slice-law.md) gives an exact mixed dependence witness. This note characterizes the directions it hides from *both* separate histograms. If the count has the predicted leading mass and the share marginal is uniform, the width H in shelf units must be an integer: the share density in the unnormalized measure is the integer number of shelves through x, and the two hypotheses force that number to equal H almost everywhere. For integer H the share and count are automatic. The depth marginal is uniform iff the linear drift on a uniform simplex is uniform modulo one.

## Exact finite test, including repeated vertex values

Write a_0,…,a_d for the vertex values of the drift, and expand
```
1 / product_(i=0)^d (z−a_i)
  = sum over distinct a and 1≤l≤mult(a) of A_(a,l)/(z−a)^l.
```
Then the depth is uniform iff, **for each residue class of the distinct real knots modulo one and each pole order l**, the sum of its coefficients A_(a,l) is zero. Missing orders have coefficient zero. This is an equality test on the finite drift direction, not an independence heuristic.

To prove it, let X be the uniform barycentric vector and V=sum a_i X_i. The uniform simplex moments give E[V^n]=n!d! h_n(a)/(n+d)!, with h_n the complete homogeneous polynomial. The sum of residues of z^(n+d)/product(z−a_i) at the finite poles equals h_n(a) by expansion at infinity; powers below d give zero. Apply this to the expansion of exp(tz) to obtain
```
E[exp(tV)] = d!/t^d ∑_(a,l) A_(a,l) exp(ta) t^(l−1)/(l−1)!.
```
At t=2πik the exponentials group by knot residues. Sequences P(k)ζ^k for distinct unit complex ζ are linearly independent over constant coefficients with the polynomial factors included: the generating function in k splits at distinct poles 1/ζ, and each nonzero polynomial introduces a pole there. Thus all nonzero integer Fourier modes vanish exactly when the stated grouped coefficients vanish. On integer-width depth intervals, a uniform drift mod one makes the available depth atoms, one per unit interval, uniform after averaging. Conversely their common fractional part determines the drift mod one.

For distinct knots the weights are simply `A_(a,1)=1/product_(b≠a)(a−b)`. No residue group can be a singleton. In dimension two, this forces three distinct knots to be congruent mod one; a repeated knot is excluded by its lone highest-order pole. In dimension three there is a genuinely different cancellation: `(0,1/2,3/2,2)` has weights `(−2/3,4/3,−4/3,2/3)`. Both residue groups cancel, although they differ by a half. More generally an even number of distinct knots symmetric around a common center cancels whenever every reflected pair differs by an integer: reflection negates the weights and preserves each pair's residue. The mixed character from the slice law remains constant in all these cases.

These are exact geometric conditions for the wheel model, not evidence that the log weights of a fixed prime support realize any listed drift direction.
