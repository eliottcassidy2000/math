# Directional bond rates can force expansion in every positive cut metric

In the [Ferrers hop model](https://github.com/eliottcassidy2000/math/blob/0e50dd1318c44e3075d97cc8902eef9365ae7401/research/tournament-fixed-gap-wasserstein-rigidity-and-inhomogeneous-cut-prices.md), the symmetric bond-rate hypothesis matters: if particles prefer one direction, the one-point prefix drift need not be a closed heat equation. This note gives the exact infinitesimal obstruction, even after choosing the best positive cut weights.

Let r_j be the right-hop rate and ℓ_j the left-hop rate of bond j on the compressed m-site path. Fix k particles, 0<k<m, and a positive price w_j for each cut. The oriented graphical coupling still preserves the pointwise order of prefix profiles. Therefore for two ordered configurations the optimal W_w transport distance is exactly the difference of their expected weighted prefix sums, by the same coupling and linear Lipschitz statistic. For **each t**, the uniform coefficient κ_w(t) is the maximum of the optimal distance over adjacent starts divided by their initial one-cut weight: the upper bound follows by concatenating a shortest initial weighted Ferrers path, and the lower bound by taking one adjacent pair.

## Exact derivative at a one-cut start

Choose the ordered adjacent starts with particle/vacancy at j,j+1 in the higher prefix profile and vacancy/particle in the lower. Outside that pair they agree. Let a,b be the common neighbor occupations at j−1 and j+2 when those sites exist. The exact time-zero logarithmic derivative of their transport cost is
```
−(r_j+ℓ_j)
 + [ w_(j−1)(ℓ_(j−1)(1−a)+r_(j−1)a)
     + w_(j+1)(r_(j+1)(1−b)+ℓ_(j+1)b) ] / w_j .
```
Omit absent-neighbor terms. The occupations a,b must be feasible with exactly k−1 particles outside the distinguished pair. To derive it, the drift at cut i is ℓ_i η_(i+1)(1−η_i)−r_i η_i(1−η_(i+1)). The three displayed cuts are the only ones whose drift changes at time zero. At the central cut the difference is −(r_j+ℓ_j); the other two differences give the nonnegative terms above. Since the coefficient is a maximum over finitely many adjacent starts all with initial ratio one, its right derivative at zero is the largest of the displayed numbers. Submultiplicativity then gives the all-time inequality κ_w(t)≤exp[t κ'_w(0+)], not necessarily equality away from time zero.

## Exact optimization in the interior-density range

Assume 3≤k≤m−3. All neighbor occupations (a,b) are then realizable, including both 0 and both 1. Put q_i=max(r_i,ℓ_i). The worst derivative at each cut is (Tw)_j/w_j, with
```
(Tw)_j = q_(j−1) w_(j−1) − (r_j+ℓ_j) w_j + q_(j+1) w_(j+1),
w₀=w_m=0.
```
T is an irreducible Metzler matrix (all off-diagonal entries are nonnegative); shift it by a constant diagonal to use Perron–Frobenius. Multiplying the coordinatewise bound by its positive left eigenvector shows that the best possible κ'_w(0+) is the top real eigenvalue of T, and the positive right eigenray is the unique optimizing price. The formula outside the interior-density range remains the maximum over only feasible neighbor occupations; replacing them by independent choices at low density can give a false obstruction.

In the uniform directed case r_j=r and ℓ_j=ℓ, the eigenvector is again the sine vector, but the optimized derivative is
```
−(r+ℓ)+2 max(r,ℓ) cos(π/m).
```
At r=2, ℓ=1, m=6, k=3 this is 2√3−3>0. Thus **every** positive cut metric has some ordered adjacent pair whose optimal transport cost initially increases. The finite process still mixes: this rules out uniform instantaneous contraction in this metric class rather than ergodicity. At r=ℓ it reduces to the symmetric heat rate, with the exact all-time ordered equality available in that case.

This directed example uses the same legal local moves and barriers as the symmetric clock. Changing only orientation rates can destroy the contraction even though the Ferrers state space and geodesics are untouched. It does not require a directed repair to extend to the other two named clocks.
