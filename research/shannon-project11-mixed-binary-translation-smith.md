# Mixed binary translations: exact largest obstruction and a full one-step Smith rule

[Hadamard's depth-one integral comparison](https://github.com/eliottcassidy2000/math/blob/f24315154eee2f3c1c2ca6b7450d26f416568d10/research/hadamard-project11-integral-depth-one-translation-smith.md) shows that the mixed Smith profile is not the pure falling-factorial profile shifted by the sum of valuations. For arbitrary numbers of odd steps and steps of valuation one in one direction, the largest Smith exponent has a closed formula. For a single valuation-one step every Smith exponent is an exact path-matching cost. This is ordinary polynomial translation over Z_2, not higher Witt gluing.

Let the polynomial degree be <N, with a odd steps and b steps congruent to 2 mod 4 (nonzero integer steps, signs permitted). Write r=a+b and m=N−r, assume m>0. For odd t the quotient Δ_t/Δ_1 is an integral polynomial or Laurent polynomial in translation by one with unit diagonal. For t=2u, u odd, the quotient Δ_t/Δ_2 is similarly an invertible integral operator in translation by two. They commute with the differences. Strip them and use T=Δ_1, so the remaining operator is T^r(2+T)^b.

In the monic falling factorial basis f_n, T f_n=n f_(n−1). Cut off the killed columns of degree <r and the zero output rows of degree ≥m. The surviving matrix has entry at row i and column j, for 0≤i≤j<m,
```
A_(i,j) = (r+j)!/i! · binom(b,j−i) 2^(b−(j−i))
```
when j−i≤b, and zero otherwise. Thus over Q_2 it factors as row weights 1/i!, the ordinary upper-shift polynomial (2I+J)^b, and column weights (r+j)!. The factors are only a rational calculation; no claim that the two diagonal weights are integral units.

## Exact largest Smith exponent

For b≥1 the inverse entry at i≤j is
```
(A^(-1))_(i,j) = j!/(r+i)! · (−1)^(j−i) binom(b+j−i−1,j−i) / 2^(b+j−i).
```
Hence the least reduction depth detecting every integral obstruction is exactly
```
max_(0≤i≤j<m) [
 r+b + s₂(j)−s₂(r+i) − v₂ binom(b+j−i−1,j−i)
].
```
This follows by clearing the denominators of the whole inverse, and applying v₂(n!)=n−s₂(n). Each maximizer names a coordinate forcing: the column of the inverse with that entry needs all of the claimed precision. This transfers the finite inverse method of the [two-Jordan Pascal comparison](https://github.com/eliottcassidy2000/math/blob/2ce0386602f1410d3408b8ad61327011f32c8eeb/05-knowledge/results/shannon-witt-two-jordan-pascal-smith-20261220.md), but the factorial weights now contribute their own carry terms.

## Full list when b=1

The nonzero bipartite support of A is a path alternating column and row vertices: diagonal edges and one superdiagonal. Every nonzero square minor has a unique matching, since two different matchings would have an alternating cycle. Therefore the valuation of the gcd of its d-by-d minors is the minimum cost of a d-edge matching in this path, with each edge weighted by the valuation of its displayed entry. Taking consecutive differences gives every Smith exponent. For an ordered list of edge weights w_1,…,w_(2m−1), the minimum costs satisfy
```
F(t,d)=min(F(t−1,d), w_t+F(t−2,d−1))
```
with F(t,0)=0 and impossible counts assigned infinity. Thus the full profile costs O(m²) scalar min-plus operations and never requires testing approximate determinants.

At a=b=1,N=4 the determinant has valuation 4 and the inverse's largest denominator valuation is 3, so the list is 1,3. When a=b=1,N=5 the path rule gives 1,2,4: diagonal weights 2,2,3 and superdiagonal weights 1,2 give successive optimal minor costs 1,3,7. These are exact finite lattice obstructions, not rank or Frobenius-gluing claims.
