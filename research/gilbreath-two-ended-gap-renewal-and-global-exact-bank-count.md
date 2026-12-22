# Opposite first failures never overlap: exact gap renewal and a global bank count

[Euler's exact one-ended cycle polynomials](https://github.com/eliottcassidy2000/math/blob/e24a767b95cbb7f717038611d696dba02c78bc0b/research/euler-gilbreath-exact-local-prefix-cycle-polynomials.md) count every local first failure with named row variables. The two-ended overlap correction has an exact simplification, not an independence approximation.

Work in the transitional-ground model, with even T=u+1≥4, M=K−T neutral marks, distance d=K−δ≥2u, and b=d−2u. A candidate at the degree-optimal bill fixes all transition contacts, omits δ neutral contacts in each ordinary row, and buys b of the 2M ground lifts. Give each column the formal weight (product of x_i for its omitted ordinary rows) times y^m, where m is its number of bought ground lifts. Keep the two m=1 choices distinct. Let C be the sum of all column weights, namely (1+y)^2 product_i(1+x_i).

## A local sign law rules out overlapping opposite first failures

At a neutral column let r be the number of bought ordinary contacts and e_v∈{0,1} record a specific ordinary endpoint. The change at that neutral in an isolating cut based at v is h_v=r−2e_v+m. At ground, it is h_g=r−m. For distinct ordinary ends v,w,
```
h_v+h_w=2(r−e_v−e_w+m)≥0.
```
For a ground end and an ordinary end the sum is 2(r−e_v)≥0. This covers every possible gap.

If the shortest failing prefix from each end meets the other, write the gap as exclusive left block, overlap, exclusive right block. In the left failure the exclusive left block is a proper prefix, so its left sum is nonnegative; the left sum on the overlap is negative. The right failure gives a negative right sum on the same overlap. This contradicts the columnwise nonnegative combined sum. Empty exclusive blocks cause no issue, since their sums are zero. Hence both first failures, when present, occupy disjoint intervals. This is exact for every physical bank, not just the minimum-omission patterns.

## Multiply one-ended survival series with one correction

Let F_a(t)=sum_(j≥1) F_(a,j) t^j mark words whose first failure from endpoint a occurs at their last column, using Euler's construction or ordinary path recursion. Let S_a(t) be the one-ended survival series. By extension through unrestricted columns,
```
S_a(t)=(1−F_a(t))/(1−Ct).
```
For a gap with ends a,b let V_(a,b)(t) mark actual words passing both tests, retaining all row and ground marks. Exact inclusion–exclusion yields
```
V_(a,b)(t) = (1−F_a(t))(1−F_b(t))/(1−Ct)
           = (1−Ct) S_a(t) S_b(t).
```
The intersection term works because disjoint first-failure prefixes of lengths j,k have an arbitrary middle of length n−j−k in a gap of length n. The right prefix is reversed into physical order; reversal does not change its marked weight. Conversely any two such disjoint first-failure words with any middle reproduce exactly the two prescribed first-hit lengths. No term with j+k>n is possible.

With gap lengths n_j, multiply the individual polynomials [t^(n_j)]V_(a_j,b_j), keeping the *same* x_i and y across gaps. The coefficient of y^b product_i x_i^δ is the exact number of banks passing every isolating cut. The row and ground budgets are thus imposed globally only once. In the [sharp isolating-cut range](https://github.com/eliottcassidy2000/math/blob/c9264fe1a8b243c48ed9fe726d997f4394215745/research/gilbreath-near-saturated-ground-isolating-cut-threshold.md), this is the number of optimal banks: T=4, or T≥6 and δ≤2T−6. Outside it this is an upper bound on the number of optimal banks, not a replacement for mixed cuts.

For example, in an ordinary–ordinary two-site gap with exactly three ordinary rows v,w,i, the simultaneous-failure polynomial is precisely x_v x_w x_i², with no ground purchases: on the first site exactly v's ordinary contact survives, and on the last exactly w's survives. At M=4, δ=2, b=0 this event accounts for four of the 216 degree-optimal banks, by completing the omissions on the other two sites. It contributes four, not zero and not the product of the standalone event counts. Direct weighted enumeration agreed with the convolution in 54 checks using ordinary–ordinary and ground–ordinary gaps, several row weights and lengths up to four.

Archive operations: [the one-edge integer-seed chamber](https://github.com/eliottcassidy2000/math/commit/eb3b315175ef400aebec21f0b19b17ae55582e69) distinguishes a physical seam from two freely assigned signs; [five-ray equality partitions](https://github.com/eliottcassidy2000/math/commit/9ac3b78f9253edc30d47e32238b652bea34e5487) motivate keeping the actual shared support in inclusion–exclusion; [two-sheet collision without prime separation](https://github.com/eliottcassidy2000/math/commit/965d37bb734f2472487d073f35611043c7065b37) suggests using a signed total on the common block rather than imposing a separation condition. This is the latent bank, not a prime wall inference.
