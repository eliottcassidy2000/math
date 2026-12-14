# Full dyadic denominator at an additive, not product-sized, cost

The [two complementary shifts](https://github.com/eliottcassidy2000/math/blob/291ef133cbdd8fff85cd1b738a169bb583805086/research/mixed_prime_all_bank_sharp_denominator_two_complementary_shifts_20261214.md) achieve reduced denominator 2^(s−1) using two balanced prime products. The [exact 2,3,5 first-quarter winner](https://github.com/eliottcassidy2000/math/blob/f750c90e17d548c20272f669be85cb1cfea133e5/research/mixed_prime_first_quarter_235_exact_prefix_box_20261214.md) suggests a different family. Shift separately in each prime direction and vary one central coefficient. [Neményi independently obtained the odd-rank choice c=p₂+1](https://github.com/eliottcassidy2000/math/blob/430969c05a05fa563281ffde059c002904f3073b/research/mixed_prime_linear_budget_full_denominator_singleton_shifts_20261214.md). The refinement here is the exact convex optimization with a parity side condition and its sharper seven-prime value. This obtains the full denominator for **every** bank at cost at most the sum of the primes (for s≥4), regardless of whether the product can be balanced.

## Exact cost of a star of individually shifted checkerboards

Let p₁<⋯<p_s, P=Σp_i and B the unit checkerboard on levels {0,1}^s. Let T_i shift one step along axis i, multiplying all weights by p_i. For each integer c≥0 take cB+Σ_i T_i B. This is a legal discrepancy: each term has zero line sums and the required high-level divisibilities. Write W(S)=Σ_{i∈S}p_i and m(S)=max_{i∈S}p_i, with W(∅)=m(∅)=0. Its exact normalized padded cost is

    C(c) = P−c + F(c)/2^(s−1),
    F(c) = Σ_{S⊂[s]} (c−W(S)+m(S))_+.

To verify this, strip the site parity sign. On a binary site whose 1-bits are S, the stripped signed weight is c−W(S). Outside the binary cube, nonzero sites have one coordinate at 2 and all others binary; the shifted cube in that one direction contributes alone, and the norm there is p_i. Their total is 2^(s−1)P. At a binary site, each direction outside S reads |c−W(S)|. Direction i∈S reads |c−W(S)+p_i|+p_i, because the two adjacent alternating pairs have stripped amplitudes c−W(S)+p_i and −p_i. This dominates the single-weight budget. Maximizing over i leaves

    W(S)−c + 2(c−W(S)+m(S))_+.

For the empty set the same formula gives c. Sum over the cube and add the exterior total, then divide by 2^s as in the [physical prefix norm](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). The maximum cannot be placed outside this sum.

## Full denominator for every bank

It suffices that F(c) is odd. Group the subsets by their largest prime:

    F(c)=c+Σ_i Σ_{T⊂{1,…,i−1}} (c−W(T))_+.

- If s is even, take c=1. Only empty T contribute, and F(1)=s+1 is odd. For s≥4 the resulting P−1+(s+1)/2^(s−1) is below P.
- If s is odd, s≥3, take c=p₂+1. Only T=∅,{1},{2} contribute positively; the next prime is ≥p₂+2 and p₁+p₂≥p₂+2. Then
```
F = (s+1)(p₂+1) + (s−1)(p₂+1−p₁) + (s−2),
```
which is odd. For s≥5 this gives cost strictly below P since F≤2s(p₂+1) and 2s<2^(s−1). For s=3 this choice gives P+(p₂+1−p₁)/2+1/4; in particular p₁=2,p₂=3 gives P+5/4. For s=2 the even construction gives P+1/2.

## Exact optimization within the star family

The star objective is a convex piecewise-linear function of c. Its slope on an interval is −1 plus the number of thresholds W(S)−m(S) below c divided by 2^(s−1). So without the full-denominator requirement it is a median problem, not a product-balancing problem. For the denominator constraint, on each interval between integer thresholds F is affine integral: if the slope of F is odd, only one parity of c works; if even, either every integer works or none. Check the allowed endpoint integers nearest the unconstrained median. One can also compute threshold multiplicities by subset-sum dynamic programming on the increasing old prefixes and scan c=0,…,P; beyond P the cost is increasing and an optimal full-denominator c cannot improve on the found bounded range (at such c the slope of F is even, so parity is constant).

For the first seven primes, P=58. The direct c=4 construction is 54+49/64. Optimizing c gives **c=14, cost 51+9/64**, because F(14)=457. This improves the known two-product-family upper bound 1429+63/64, but is not a lower bound on arbitrary trades. With the first three primes the star gives the independently proved exact first quarter 45/4 at c=4. The normalization is by H, not by the number of arcs of a tournament, and it does not assert a #600 result.

### Reproduce the seven-prime optimum with an integer histogram

```js
const ps=[2,3,5,7,11,13,17], P=58, Q=64;
const d=Array(P+1).fill(0), h=Array(P+1).fill(0);
d[0]=1; h[0]=1; // empty S; d records subset sums before the next maximal prime
for (const p of ps) {
  for(let j=0;j<=P;j++) h[j]+=d[j];
  for(let j=P;j>=p;j--) d[j]+=d[j-p];
}
let F=0,count=0,best=[Infinity,0,0];
for(let c=0;c<=P;c++) {
  if (F%2 && Q*(P-c)+F<best[0]) best=[Q*(P-c)+F,c,F];
  count+=h[c]; F+=count;
}
if (best.join()!=="3273,14,457") throw Error(best);
```

The histogram computation uses O(sP) arithmetic operations and O(P) space. A separate literal replay evaluated all coordinate prefixes on the ternary grid for 624 banks and coefficients (contiguous banks of the first ten primes, sizes 2–7, c=0,…,15). It matched the closed formula in all cases, giving raw numerator 6546 over 128 at the seven-prime optimum.
