# Sharp worst loss for a full Teichmüller cluster of marked jets

This extends the [two-mark Hermite comparison](https://github.com/eliottcassidy2000/math/blob/94c0f4b2967820a5e82abd459d0f3967ef4d1511/research/frobenius-window-hermite-jet-collision-smith.md) and the [equal-length corner certificate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/b88bc36cc634296747e22fff3fea49b601a233cd/research/hermite-two-mark-all-order-smith.md) to an entire cluster. In a full residue fiber, extra marks can *reduce the excess precision cost* by cancellation. The precise analogue of the largest ordinary Vandermonde Smith slot uses the whole inverse Taylor jet, not just pairwise distances.

## Any bank, any depth: formula for the last slot

Over a complete DVR R with normalized valuation v, take distinct integral marks a_i of multiplicities r_i. Compare the integral monic box of degree <Σr_i with the Taylor packets of lengths r_i. Set
```
P_i(X)=∏_{h≠i}(X−a_h)^{r_h},
D_i=P_i(a_i),
u_i(t)=P_i(a_i+t)/D_i,
c_{i,j}=[t^j] u_i(t)^(−1).
```
The largest Smith exponent of the comparison is exactly
```
max_i { v(D_i) + max_{0≤j<r_i} (−v(c_{i,j})) }.
```
As usual v(0)=+∞ and c_{i,0}=1. The inverse column for the coefficient of t^b at mark i is P_i(X)(X−a_i)^b times the degree-<(r_i−b) truncation of u_i(X−a_i)⁻¹, divided by D_i. This interpolates the required monomial jet and vanishes to the other multiplicities. Translation by integral a_i preserves coefficient content; multiplication by the monic integral P_i and by the monomial also preserves content (reduce a primitive factor mod the uniformizer). Thus the denominator of this column is exactly the displayed expression for the coefficient range j<r_i−b. The worst range is b=0. Taking the largest denominator of the inverse matrix is invariant under integral basis changes and equals the largest Smith slot.

For length two at every mark this specializes to
```
max_i [ 2 Σ_{h≠i} v(a_i−a_h) + max(0,−v(2Σ_{h≠i}1/(a_i−a_h))) ].
```
For example over Z_3 the three marks 0,3,6 have largest exponent 4, rather than the pairwise-max prediction 5 from assigning an extra separation digit to all three roles. The middle harmonic sum vanishes, and the endpoint harmonic sums after multiplying by 2 are 3-adic units.

## A closed formula in the full Frobenius bank

Let R be the unramified DVR of residue cardinality q=p^f, so v(p)=1. Let b run over all q roots of X^q−X in R (the Teichmüller representatives including zero). Use marks a_b=d b with v(d)=k≥1, all with the same jet length r. If 2≤r≤p, the exact largest Smith exponent is
```
r(q−1)k + max(0,(r−1)k−f).
```
Here f is an actual cancellation credit, not a determinant normalization. In particular a full first-derivative bank at cluster depth k≤f needs exactly its pairwise denominator budget 2(q−1)k, *with no extra loss* from the derivative. For q=2 the formula specializes to 2k+max(0,k−1)=3k−1, agreeing with the complete two-mark dyadic Smith calculation.

**Derivation.** The monic root polynomial of the cluster is F(X)=X^q−d^(q−1)X. At a_b all other differences have valuation k and v(D_b)=r(q−1)k. Write G_b=F/(X−a_b), so u_b(t)=(G_b(a_b+t)/G_b(a_b))^r. For b≠0 and 1≤j≤r−1, the coefficient of t^j in the normalized G_b is
```
binom(q,j+1) · a_b^(−j)/(q−1).
```
After t↦d·t, its valuation is f for j+1<p and f−1 for j+1=p. This follows from binom(q,m)=(q/m)binom(q−1,m−1), with the last binomial a unit for m≤p. If r<p, in the coefficient of t^j in the inverse rth power the linear term in that normalized coefficient has valuation f, whereas all terms with at least two factors have valuation ≥2f. If r=p, for j<p only binomial outer coefficients with index ℓ<p appear and each nonconstant binom(−p,ℓ) is divisible by p. The j<p−1 coefficients have valuation f+1 by the same strict separation; at j=p−1 the linear term has valuation f, and all nonlinear terms still have valuation at least 2f+1, since they cannot use the highest input coefficient. Scaling the parameter back removes jk from the jth valuation. The highest degree gives the maximum extra denominator (or zero when that extra is negative). At b=0 the normalized G is 1−(t/d)^(q−1); no term of positive degree <r occurs unless q=r=p, in which case the extra coefficient has valuation 1−(p−1)k, the same budget. This completes the proof.

The determinant gives r²·binom(q,2)·k, which is a sum of costs and cannot identify this last slot. Nor is this a source claim that the selected Witt coordinates factor as a scaled Teichmüller residue bank. To use the formula in the deobfuscation, exhibit the actual marked coordinate map first; control its unit and nonunit parts before attempting a uniform height estimate.

## Archive transfers

- [Vandermonde residue-tree precision](https://github.com/eliottcassidy2000/math/blob/e89af5ec9fe113a652735599f5f2b884fe56a005/05-knowledge/results/shannon_prime_power_vandermonde_one_unit_defect_20261212.md): ordinary Lagrange denominators become truncated inverse jets. The formula collapses to the old product when every r_i is 1.
- [Isothermal pentagon endpoint comparison](https://github.com/eliottcassidy2000/math/blob/4c7f21d4471dc178b6ea13e151f9956a098cab2f/research/nemenyi-pentagon-prime-power-endpoint-smith-and-mixed-digit.md): keep the same shared endpoint parameter. The Teichmüller cancellation here changes that integral bank's Smith slot, rather than identifying two separate branch reductions.
- [Actual wheel proper-margin Smith chart](https://github.com/eliottcassidy2000/math/blob/6d4b23eb0418b3063c1f49b371e2ed232b2f766c/research/gilbreath-based-margin-quotient-all-characteristic-smith.md): isolate the based integral chart before dividing out a scale. Here Gauss content makes translation and the monic factors honest unit operations, so the credit cannot come from changed normalization.
