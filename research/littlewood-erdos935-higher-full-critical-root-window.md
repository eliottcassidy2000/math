# Higher-full escapes at their critical root width

The [critical square-window law](https://github.com/eliottcassidy2000/math/blob/51fb7edeb5ef0ad2924d374fdef6a69dcdb011f2/research/erdos935-square-root-window-escape-law.md) has an unconditional higher-full counterpart with a simpler collision bound. Fix an integer r≥3, set P=N^(1/r), and take k/P→c>0. Choose a uniform integer start n∈[N,2N). A marked escape is p>k prime with p^r|n+j at 0≤j<k. This is exactly how a prime above the width can enter the r-full part of the whole block: it cannot divide two different sites.

For t≥1 define the finite sum
```
G_r(c,t) = c Σ_(d≥1) [ (2/d)^(1/r) − max(tc,(1/d)^(1/r)) ]_+ .
```
Then the probability of at least one escape is
```
(G_r(c,1)+o(1)) N^(2/r−1) / log P.
```
For 0<c<2^(1/r), conditioned on escape there is asymptotically one mark, its valuation is exactly r, and the joint limit for p/k>t and j/k∈[u,v) is (v−u)G_r(c,t)/G_r(c,1). At fixed c this is the finite cofactor mixture, not the dilute Pareto law.

**First moment.** Write n+j=d p^r. The cofactor d is bounded in terms of c,r. Away from the endpoints N,2N by k, each d p^r carries exactly k starts, of which (v−u)k+O(1) have a marked index in the required interval. The p-ranges lost near the endpoints have bounded length, since the derivative of d p^r on p≍P is ≫P^(r−1). The prime number theorem in each fixed ratio interval therefore gives the indicated first moment. Also p^(r+1)>2N+k for all eligible primes once N is large.

**Collision count without a two-prime sieve.** If two distinct marks occur, their primes differ because two multiples of the same p^r are farther apart than k. For fixed bounded cofactors d,e, collision requires |d p^r−e q^r|<k, hence |q−α p|≪P^(2−r) with α=(d/e)^(1/r). A fixed rational α yields no collisions for distinct large primes: at this shrinking distance equality would be necessary, and rational equality of two distinct primes can occur only for bounded primes dividing the numerator or denominator.

For irrational α, suppose two possible integer pairs have distinct first coordinates p₁,p₂. Set h=|p₁−p₂| and let b be the correspondingly signed difference of their second coordinates, so |αh−b|≪P^(2−r). The integer d h^r−e b^r is nonzero. The factorization of the difference of r-th powers gives |αh−b|≫ h^(1−r) (bounded h is harmless). Thus h≫P^((r−2)/(r−1)). There is only one possible q per p for large P, so there are O(P^(1/(r−1))) colliding pairs even before requiring primality. Each pair covers at most k starts. The resulting normalized collision count is O(P^(1+1/(r−1)−r)), which is smaller than P^(2−r)/log P. This proves the marked limit and shows why the r≥3 critical strip is easier than the fixed-width strip in the square case. No pointwise #935 assertion follows from the average law.
