# Every sufficiently large short interval contains off-rail gaps

This strengthens [Hadamard's short-interval density obstruction](https://github.com/eliottcassidy2000/math/blob/622a18a8a7dfb9b58e7d08a874d9f32afc157f2f/research/gilbreath-three-loss-short-interval-density-obstruction.md). An on-rail gap at height H is 2(1+Ht), t a nonnegative integer. There are absolute constants c>0, H0, X0 such that, for X≥X0 and every H≥H0, the consecutive primes inside [X,X+2X^(21/40)] have at least c X^(21/40)/log X off-rail gaps. In particular the old H ≫ log X proviso can be replaced by an absolute H0. This is asymptotic and scoped to the all-on-rail progression in the odd three-loss route; it is not an explicit numerical threshold or a proof of Gilbreath.

## Uniform affine singular-series sum

For even d the prime-pair singular series is an absolute constant times
`S(d)=∏_(p>2, p|d)(1+1/(p−2))`.
Put g(m)=∏_(p|m) 1/(p−2) on odd squarefree m and zero otherwise. Then S(d)=sum_(m|d)g(m). In a bounded palette d=2+2Ht≤D, no odd prime dividing H divides d. Each remaining squarefree m restricts t to one class mod m, so
```
sum_(0≤t≤K) S(2+2Ht)
 ≤ (K+1) sum_m g(m)/m + sum_(m≤D) g(m)
 ≪ K+1+log(2D),         K = floor((D−2)/(2H)).
```
The first Euler product converges; the second sum is bounded by the product over 2<p≤D, which is O(log(2D)) by Mertens, since the difference of the logarithms from the Mertens factors is absolutely summable. This is uniform in H, including H>D and composite H. In contrast, estimating each shift separately loses a growing factor.

## Short-interval comparison

Write Y=2X^(21/40). The prime count in [X,X+Y] is at least c0 Y/log X for an absolute c0>0 and sufficiently large X, by [Baker–Harman–Pintz, end of the proof on p. 562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31) applied at the right endpoint; their backward interval is contained in this forward interval for large X. Hence the number of consecutive gaps inside is at least (c0/2)Y/log X. Choose D=C log X for a fixed C≥8/c0. The gaps are disjoint and their total length is ≤Y, so at most Y/D are longer than D.

For each even shift d≤D the uniform interval Selberg upper bound for the forms n,n+d is O(Y S(d)/(log Y)^2); it counts all prime pairs and therefore upper bounds actual consecutive pairs. For the primary sieve method see [Green–Tao, Restriction theory of the Selberg sieve](https://jtnb.centre-mersenne.org/item/?id=JTNB_2006__18_1_147_0), or the direct [Selberg sieve upper bound](https://terrytao.wordpress.com/2015/01/21/254a-notes-4-some-sieve-theory/) obtained by sieving two residue classes away from the divisors of d. Shifting the start of the interval does not change the residue count error per modulus; the forms count is uniform as 0<d≤C log X. Summing the affine bound gives at most
```
O((Y/log X)(1/H + log log X/log X))
```
short on-rail gaps. With the fixed C, take H0 large enough and then X0 large enough; this is at most (c0/8)Y/log X. The long-gap charge is another (c0/8)Y/log X. Subtract both from the consecutive-gap count. The remaining gaps are short and off the rail, giving the claimed c.

Thus any all-on-rail plateau of height H≥H0 starting at sufficiently large A must span less than 2A^(21/40), with no extra condition relating H to log A. Combining with the paired span from the earlier work gives 2(H+2) floor(L/2)<2A^(21/40). Along any growing sequence of admissible all-on-rail plateaus with H ≳ L →∞, this gives A ≫ L^(80/21) without the former additional hypothesis H ≫ log A. Ordinary repairs inside the rail change t and are already included in the bound: they do not count as off-rail gaps.

## Uniform all-height corollary and a vanishing on-rail fraction

The finite-height exception can be removed altogether. For 2≤H<H0, take any prime divisor l of H. If l is odd, consecutive on-rail gaps advance the prime residue by 2 mod l, so l−1 consecutive such gaps would present l successive prime labels in all residue classes, including zero. For X>H0 this is impossible. For powers of two the residue test does not give this argument. Thus the uniform conclusion here applies to **all odd H≥3** and to even H with an odd prime divisor. In particular, for the odd three-loss route the constant H0 threshold can be dropped: divide the successive gaps into blocks of l−1, each of which has at least one off-rail gap. The factor 1/(H0−1) is absolute. Combined with the sieve for large H, the off-rail fraction is bounded below absolutely in every sufficiently large window at every odd H≥3.

There is also a quantitative large-H conclusion. Choose D=log X·sqrt(min{H,log X}) instead of fixed C log X. The uniform two-form sieve applies in exactly the same manner for d≤(log X)^(3/2), since the moving interval remains of polynomial length. Dividing the long-gap and short on-rail upper bounds by the lower prime count shows that the **on-rail fraction** is O(H^(−1/2)+(log X)^(−1/2)). Thus if H tends to infinity even arbitrarily slowly, the progression captures a vanishing fraction of the actual consecutive gaps in every such interval, not merely a fraction bounded below one.
