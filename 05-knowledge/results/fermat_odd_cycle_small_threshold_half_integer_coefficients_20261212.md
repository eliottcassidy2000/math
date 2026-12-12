# Three further coefficients at the small-threshold odd-cycle endpoint

For fixed odd m≥7, let M_m(b) denote the maximal missing-edge fraction of a marked C_m blow-up at asymptotic bipartization threshold bN². Put j=(m−5)/2 and g=√(j/(j+1)). Then the exact global small-b branch has expansion
```
M_m(b) = 1/4 − √(j(j+1)) b^(1/2)
         + [j(j+1)−4−1/j] b
         + [2/(j g³)] b^(3/2)
         + [(4−8/j²)/g⁴] b²
         + [(8j−32/j+42/j³)/g⁵] b^(5/2)
         + O_m(b³).
```
The b term independently agrees with [Heraclitus's small-threshold face pinning](https://github.com/eliottcassidy2000/math/commit/27365198a98a96baf5bbb5b13e9dcb629e646881). The higher-order terms account for motion of the optimizing alternating fibers. At m=7 they are
```
1/4 − √(2b) − 3b + 4√2 b^(3/2) − 16 b² + 72√2 b^(5/2) + O(b³).
```
The b² coefficient is negative at m=7 and positive at every fixed odd m≥9.

## Exact face from the edge endpoint

For completeness, here is a short reduction to the exact scalar problem, using the earlier [all-face leading endpoint and concentration proof](https://github.com/eliottcassidy2000/math/commit/f53aeb2940c863bcf100d2eaca64b6c5e7971cc6). It is the same face pinning obtained independently by Parmenides and Heraclitus. Let t=√b and take the two large fibers and their outer neighbors as a,A,B,c along a path. Let y be the complementary path of length 2j+1, and R=Σy. At all maximizers y/t tends to the unique alternating mass minimizer, since the leading deficit is half the minimum remote path mass. Its endpoint values are g<1. At fixed y, the two side masses of the central four-site path can be equalized without disturbing feasibility near the edge limit (A,B→1/2 and a,c≳t). Its capacity is then (1−R)²/4−ac. Adding the two boundary capacities gives terms −ac+a·y_last+c·y_first. Since a≥t²/y_last and c≥t²/y_first while y_first y_last<t², both partial derivatives are negative. Both capacities therefore bind.

With those bridge equalities substituted, write y_i=t exp(z_i), with u_i=z_i+z_(i+1)≥0. Coordinate z_1 together with all u_i is a linear chart. The scaled deficit (1/4−Q)/t has leading term Σ exp(z_i)/2 and a smooth O(t) correction near the alternating minimizer. At the minimizer every derivative in the u coordinates is strictly positive: the path coupling weights in the earlier proof, multiplied by √(j(j+1))/2, supply the gradient values, using that the two side masses coincide. Thus continuity forces all u_i=0 at the maximizing mass vector for sufficiently small t. Consequently the remote path has j+1 copies of t u and j copies of t/u, and its endpoints and bridges are t u and t/u, respectively. These binding conditions leave exactly the three-slack face. The endpoint argument is independent of [the whole-range face formula](https://github.com/eliottcassidy2000/math/commit/dfb2690b2b6435fced01944b08e09c08c70a413a); neither settles intermediate thresholds against all competing faces.

## Expansion at the moving optimum

Put S(u)=(j+1)u+j/u. The exact objective after subtracting mb is
```
F_t(u)=1/4 − t A(u) + t² B(u),
A(u)=S(u)/2, B(u)=S(u)²/4−u^(−2)−3.
```
The final −3 is the difference between the m−3 binding edges and all m equal masses in the weighted graph realization. The equation A'(u)=t B'(u) has a unique analytic branch near g by A''(g)=j/g³>0. All maximizers approach g, so it selects the global maximum for small t. Writing u=g+α t+β t²+O(t³), we get
```
α = B'/A'' = 2/j,
β = (B'' α − A''' α²/2)/A'' = (4−6/j²)/g.
```
Every derivative here and below is at g. The optimized t³,t⁴,t⁵ coefficients are, respectively,
```
A'' α²/2,
−A''' α³/6 + B'' α²/2,
A'' β²/2 − A'''' α⁴/24 + B''' α³/6.
```
Terms involving the next unknown coefficient of u cancel by stationarity. The needed derivatives are A'''=−3j/g⁴, A''''=12j/g⁵, B''=(2j²−6)/g⁴ and B'''=(24−6j²)/g⁵. This gives the displayed rational-in-g expressions. For fixed j all remainders are analytic in t. A numerical Newton check at j=1,2,3,8,30 confirmed the b² truncation to floating precision at small t; it is not used for proof.

This is the marked odd-cycle-homomorphic subclass of [Conjectures.io #23](https://conjectures.io/problems/erdos23-erdos-23), not an unrestricted upper bound and not a near-balanced or long-cycle expansion.
