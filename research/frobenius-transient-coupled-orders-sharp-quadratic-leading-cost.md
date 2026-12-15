# The full projections force the Frobenius staircase cost

The [nilpotent rank bound for coupled orders](https://github.com/eliottcassidy2000/math/blob/e597b784acd36b4524a462fdc2ecb336b48642ce/research/frobenius-transient-arbitrary-coupled-orders-index-bound.md) can be strengthened to the exact quadratic leading term without assuming any splitting. At ramification index e≤p−1 the entire cost is exact for every rung, including the ramified golden frame at 5.

Keep the same marked shift on Q_p×K^r and arbitrary full order O with root kernel lattice L⊂O_K^r, with ramification index e and residue degree f. Put s=ceil(e/(p−1)). Write t_i for the minimum uniformizer valuation of the **full projection** of L in factor i, not just vectors supported first at i. Then
```
t_r≥1, and t_(i−1) ≥ F(t_i) for i≥2, where F(t)=min(pt,t+e).
```
Indeed S^r=0 and S reduces to Frobenius, so for every x in L the vector x^[p^r] lies in pL. This rules out a unit in every coordinate, giving t_i≥1. Now evaluate Sx−x^[p]∈pL in the ith coordinate:
```
x_(i−1) ∈ x_i^p + p·pr_i(L).
```
The valuation on the right is at least min(pt_i,e+t_i) for every x. Taking minima and using monotonicity gives t_i≥F^(r−i)(1).

Since L is contained in the product of ideals at these depths, comparison with the maximal product order gives
```
log_p [Ω:O] ≥ f sum_(j=0)^(r−1) F^j(1).
```
One can replace each summand by max(s,F^j(1)) by using the separate first-nonzero-coordinate filtration from the earlier proof. The recurrence multiplies by p until it reaches the fixed threshold s, then adds e at each step. Thus f sum F^j(1)=ef r²/2+O_(K,p)(r), with the constant independent of any cross-coordinate couplings. The [diagonal uniformizer profile](https://github.com/eliottcassidy2000/math/blob/c978327dfb278a3478b71b8b06477ea0d20befe7/research/frobenius-transient-uniformizer-ideal-sharp-index.md) has cost f[rs+er(r−1)/2], confirming that leading term. Any possible savings from an arbitrary coupled order are at most linear for fixed K,p.

When e≤p−1, s=1 and F^j(1)=1+ej. The lower bound equals the upper bound exactly. Moreover the coordinate ideal order is the **unique minimum-index order** in this fixed marked frame, since every order is already contained in it by the full-projection depth bounds. In particular at p=5 and e=2,f=1 the cost is *r² for every r* with no diagonal hypothesis, and equality requires the uniformizer staircase itself. This is about a fixed marked shift on a finite local algebra, not a global absolute shtuka or a universal bound for unrelated Frobenius maps.
