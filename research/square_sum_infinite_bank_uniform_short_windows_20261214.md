# One center-23 bank with the improved density in uniform short windows

[The single infinite-bank construction](https://github.com/eliottcassidy2000/math/blob/ed4d23ae4e8c1d683aa69d3d38e25cf15b6d5ab5/research/square_sum_single_infinite_positive_lower_density_bank_20261214.md) beats the periodic density at every large *prefix*. Using a wider factor threshold and the short initial part of Hooley's sieve, the same construction beats the periodic density in **all moving intervals** of length at least X/(log X)^(1−ε), for every fixed ε>0.

**Statement.** Let D=2C be squarefree and C positive odd; let B be an independent periodic root bank of density β. There is a single independent bank A such that, uniformly for 1≤H≤X and large X,
```
 |A ∩ (X,X+H]| ≥ (1+β)H/2 − O_(C,B)(X log log X / log X).
```
In particular at center 23 the coefficient is 9573/10780. This concerns port-root counts of one bank, not leaf heights or a claim at arbitrarily short intervals.

## Keep the infinite bank fixed and make the deletion negligible

For large t outside B, mark t if F(t)=t²−D has a prime factor greater than t(log t)^4. Call the marked set G and take A=G ∪ (B∖N(G)). If t has a neighbor b then F(t)=(z−b)(z+b) with both factors positive. In the range of large t, z+b<3 max(t,b), so a marked root cannot see a smaller root. In particular G is independent. To have a marked neighbor of b≤2X, one needs t(log t)^4<6X, whence t≪X/(log X)^4. Each t has at most τ(F(t)) neighbors. The elementary bound Σ_(t≤T, F(t)>0) τ(F(t))≪_D T(log(2T))² suffices: count divisors at most T by the hyperbola trick, use #roots mod d ≪_D τ(d) and sum (T/d+1)τ(d). Thus all deletions of B through 2X cost only O(X/(log X)²).

## Logarithmic mass in every moving interval

Fix one omitted residue mod q, where q is the fixed palette period. For t in that class and X<t≤X+H≤2X, the mass Σ log F(t) is 2(H/q)log X+O_(q,D)(H+log X). For primes p≤2X count divisibility by prime powers by CRT. At good primes there are 1+χ_D(p) roots, with the same count at all higher powers. The main terms give (H/q)log X+O_(q,D)(H), by the fixed-character prime number theorem and the convergent higher-power sums. The point-count errors cost O_D(log X·π(2X))=O_D(X), since for each prime the number of contributing powers times log p is O(log X). The fixed bad primes can be counted ignoring the residue restriction, using bounded prime-power root counts, at cost O_(q,D)(H+log X). This is the same Chebyshev budget as the [finite-window isolation theorem](https://github.com/eliottcassidy2000/math/blob/b5588740e318d61f5b618c6a2c9fdd221868c20f/research/square_sum_fixed_center_large_prime_isolated_ports_20261214.md), applied on (X,X+H].

It remains to pass through the additional prime range from N=2X to N(log N)^4. For this range use [Hooley, *On the greatest prime factor of a quadratic polynomial*, (9), (46), and the first sum in §9](https://archive.ymsc.tsinghua.edu.cn/pacm_download/117/6028-11511_2006_Article_BF02395047.pdf#page=18). In his notation V_N(v)=Σ_(v<p≤ev) # {t≤N: t²≡D mod p}. Uniformly for N≤v≤N(log N)^4, the log denominator of the sieve bound in (46) is ≫ log N (in the sum in §9 the argument α=log(v/N) is O(log log N)). Thus each multiplicative e-bin has weighted mass O_D(N), even counting *all* t≤N and not only the selected residue/interval. There are O(log log N) bins. These primes cannot occur squared in F(t) on this window. Consequently there is at least (H/q)log X−O_(D,q)(X log log X) mass at primes greater than N(log N)^4, and these roots are marked by the fixed rule. Each contributes at most 2log X+O(1). This gives H/(2q)−O_(D,q)(X log log X/log X) marks in each omitted residue class. Summing over the fixed number of classes and adding the surviving B-roots proves the bound.

The same infinite leaf lift as in the prefix construction, if desired, deletes only O_η(X^η log X) roots through 2X; this preserves the moving-window bound, with no claim that the leaf labels remain below the port window.
