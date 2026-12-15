# After prime-power tangent gluing: Smith rigidity and the rank precision budget

The [weighted-cycle result](https://github.com/eliottcassidy2000/math/blob/4b88032742187ebfd567cff2e2d00e87cd4be464/research/scalar-angular-tangent-prime-power-weighted-cycle-lifts.md) determines whether prescribed integral flags admit compatible multipliers and how many exist. The [four-flag Heron test](https://github.com/eliottcassidy2000/math/blob/fb93c13b27b8eb1223f94202c4d9c544940ee5ba/research/scalar-angular-four-flag-quadric-heron-obstruction.md) determines the residual rank. These are two different precision ledgers.

## Fixed full flags: every compatible form has the same Smith list

Over R=Z/p^h take any basis from the spanning points, which is possible by reducing mod p. Let A be the square matrix whose rows are the prescribed tangent covectors evaluated on those basis vectors. In that basis every compatible form is of the form diag(λ_i) A with each λ_i a unit. Left multiplication by that diagonal is invertible over R. Thus all compatible forms have the very same invariant factors, including the multiplicities of zero factors, not merely the same residual rank. This does not require the full-precision comparison graph to be connected. It applies with fixed full covectors, not when some covector values themselves may still change.

## Variable Gram entries: the weakest entry is the exact determinant precision

Consider a transverse hollow symmetric 4×4 Gram chart with six unit entries. Now vary those six entries independently in their prescribed residue classes s_ij mod p^(h_ij), h_ij≥1, keeping the chart symmetric. Put H=min h_ij and write D for its Heron determinant. If the residual chart is nonsingular then every completion is nonsingular. If the residual chart is singular then:

* the set of possible determinant values is the entire coset D mod p^H;
* for independent uniform completions modulo p^K (K≥max h_ij), determinants are uniform on the corresponding coset modulo p^K;
* every completion has three unit invariant factors, so the exact remaining invariant factor is governed by v_p(D). Below precision H this valuation is fixed if D is not 0 mod p^H. If D is 0 mod p^H, every larger valuation and the identically zero option occur over Z_p.

**Proof.** Let X,Y,Z be the opposite-edge products. At a residual zero of D, the parametrization in the four-flag note gives Y/X=t² and Z/X=(1+t)², with t≠0,−1. The three partial derivatives with respect to X,Y,Z are respectively −4Xt(1+t), −4X(1+t), 4Xt. All are units for odd p. Each individual Gram entry is multiplied by a unit in its own complementary product, so its derivative is a unit too. Fix the other five and vary an entry with precision H. The resulting quadratic has unit derivative throughout its residue class, hence for every specified output in the coset there is exactly one lift at each next digit. Explicitly, adjusting the selected entry by a·p^k changes the next determinant digit by a times the unit derivative. This proves the coset and uniformity assertions even after averaging over the other five entries. Any principal triple is a unit minor, because its determinant is twice the product of its three unit entries. The first three invariant factors are therefore units, leaving only the determinant.

In particular, with six independent uniform units, the probability of v_p(D)≥k is
```
(p−2)/(p−1)^2 · p^(−(k−1))     for k≥1.
```
The first factor is the finite-field census; each higher digit costs exactly a further factor p. Ratios alone need not see any of these digits: s_12=2+p^k with s_34=2 and all other entries 1 gives v_p(D)=k for any k≥1, while the symmetric pair ratios and all cycles are identically 1. Setting s_12=2 instead gives determinant zero without changing any ratio. The differentiating read is a magnitude read, not an additional triangle test. This is a scalar local comparison, not the released Lean projective object.
