# The Gaussian parity window has an exact cut series

[Shannon's weak-energy TV result](https://github.com/eliottcassidy2000/math/blob/6ff428769b723fa1e7d76c87e5580087bf42d5e7/research/shannon-subdivided-core-weak-energy-tv-series-classes.md) identifies series classes at quadratic order. After merging those classes, the next disagreement from a bank of independent cycles is governed by the *first relation among their signs*, not another adjustment of the energies.

Let C be the sign group (uniform cycle-space signs), restricted to one representative of each series class of a bridgeless core. Name the quotient signs σ_i and the class energies t_i≥0. Merge the Gaussian observations in each class along the vector of their square-root energies, so the effective conditional means are σ_i√t_i; orthogonal coordinates are independent untouched Gaussians. Define
`D={S : product_(i in S) σ_i is identically 1}`.
It is the binary cut space restricted to the chosen representatives. It has no singleton or pair. Compare the resulting Gaussian mixture P to P_0, the same energies but independent fair class signs, under reference law γ (independent standard normals).

## Exact formulas

Writing L=dP/dγ, L_0=dP_0/dγ, and a_i=√t_i Z_i, the finite expansion is
```
L_0 = exp(−sum t_i/2) prod_i cosh(a_i),
L−L_0 = L_0 sum_(empty≠S in D) prod_(i in S) tanh(a_i).
```
Indeed `exp(σ a)=cosh(a)+σ sinh(a)`, and the sign expectation selects exactly the relations. Distinct terms of the difference are orthogonal in L²(γ), since the odd factors occupy different sets. Gaussian integration, or the fact that the product of two independent uniform cycle-space signs is uniform again, gives
```
χ²(P||γ)+1 = prod_i cosh(t_i) · sum_(S in D) prod_(i in S) tanh(t_i).
```
The extra term over χ²(P_0||γ) is exactly the squared L² separation of L and L_0.

## Sharp leading TV for detecting *dependence*

Take t_i=T w_i at fixed weights and let g be the size of the smallest nonempty relation having all positive weights. If no relation is live, the two models agree for all T. Otherwise
```
TV(P,P_0) =
  (T^(g/2)/2) E| sum_(S in D, |S|=g) prod_(i in S)(√w_i Z_i) | 
  + O(T^((g+1)/2)).
```
This follows by expanding the finite sinh/cosh sum in L¹(γ), using finite exponential Gaussian moments. Signs for distinct squarefree monomials are orthogonal even when their terms overlap, so the coefficient is strictly positive. This is not the order-T distance to uniform Gaussian; it is the first term distinguishing a real glued chart from an independent model with the **same** leading TV and the same series-class energies.

On a three-path theta, the three signs have product +1 and no other nonempty relation. Hence the full dependence signal is exactly
```
TV(P,P_0) = 1/2 prod_i (2Φ(√t_i)−1).
```
Here the expectation of e^(−t/2)|sinh(√t Z)| equals 2Φ(√t)−1 by integrating the two shifted Gaussian densities on the positive half-line. A sign test on the product of the three observations is optimal for distinguishing P and P_0: it is the sign of L−L_0. The leading term is (2/π)^(3/2) √(w_1 w_2 w_3) T^(3/2)/2. This is a three-register analogue of the [third-order Johnson seam](https://github.com/eliottcassidy2000/math/blob/fa864dc9c801281308ceba9b672d33cb91413fc4/research/gilbreath-johnson-fence-three-coefficient-holonomy.md): the lower views agree, but a marked triple carries the first nontrivial relation. The mechanisms are distinct (binary cut character here, permutation transport there). All statements concern repair models, not prime adjacency.
