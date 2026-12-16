# Full-width joint Pascal pooling modulo sixteen costs exactly (4N²−7)/3

**Independent-register model** at dyadic depth N≥4, with the seed contribution supplied. For k≥N adjacent bulk apices the exact read count is **Nk+(N²−7)/3**. In particular at k=N=64 it is **5,459**, compared with [5,119 at modulus eight](https://github.com/eliottcassidy2000/math/blob/7eb482b70bf2a797d57f3e3da2218e991cff45d1/research/gilbreath-joint-apex-mod-eight-exact-full-width-count.md). This measures interval read cost, not the prime-wall height.

The prefix charge is G_n(X)=(1−X)(1+X)^(n−1), now read modulo eight because the overlap term is multiplied by two. With P the least power of two at least n, a balanced component is the restriction of a P-periodic Boolean indicator, by reducing its recurrence mod two. Since k≥P, every residue is present and all cyclic equations modulo eight apply. As before, the optimum is n+k minus the maximum number of balanced components. The necessity applies on the all-zero adaptive transcript.

## A period-q coset activates at n=2q

For a power of two q≥4 work modulo X^q−1, and set A=(1+X)^q. Modulo four, A=2(1+X^(q/2)), so A²=0 modulo eight. Also (1+X)^(2q−1)=0 modulo four: multiply A by the mod-two all-ones word of length q and use the two shifted copies. Therefore
`G_(2q)=2(1+X)^(2q−1)−(1+X)^(2q)=0` modulo eight.

At n=2q−1, the first term 2A(1+X)^(q−2) vanishes mod eight, since after extracting 4 its reduction mod two is (1+X)^(3q/2−2) and 3q/2−2≥q. But the constant coefficient of (1+X)^(2q−1) in the cyclic ring is 1+binom(2q−1,q)=4 mod eight. To check the binomial congruence, write it as the 2-adic product of 1+q/i for 1≤i<q. Only i=q/2,q/4,3q/4 affect mod eight; their factors are 3,5,5. Hence G_(2q−1) is nonzero and no earlier G can vanish (subsequent G's multiply by 1+X). This proves the exact threshold for period-q cosets. Period two is the small exception: G₂=1−X² already vanishes there, as do all later charges.

## Non-power rows have no two-site balanced component

For P≥8 and P/2<n<P, the mod-two recurrence forces the indicator weight even. Suppose it has exactly two sites spaced d mod P. For d=P/2 this is a single coset of period P/2; the threshold above rules it out since n<P. Otherwise evaluate the cyclic product of G_n and the two-site indicator at a primitive P-th root ζ in the dyadic cyclotomic field. Normalize v(1−ζ)=1, so v(2)=P/2. These facts follow from the Eisenstein polynomial for ζ−1 obtained by translating X^(P/2)+1. Both 1−ζ and 1+ζ have valuation one. The two-site factor, up to a unit, is 1+ζ^d and has valuation 2^v₂(d)≤P/4: ζ^d has order at least four, and the same cyclotomic uniformizer count applies at its lower rung. The product thus has valuation n+2^v₂(d)<3P/2. It cannot be divisible by eight. Reflection of the indicator in switching from recurrence to polynomial multiplication does not affect this test.

The smallest component therefore has four residues, attained by cosets of period P/4 (threshold 2(P/4)≤n, or the period-two exception). So the non-power rows n≥5 have P/4 components. For a power n=P≥4, a singleton already fails modulo four by the earlier boundary expression, and period P/2 cosets give exactly P/2 components. Small rows n=1,2,3 have 1,2,2 components directly.

In a dyadic band Q≤n<2Q with Q≥4 the component count sums to Q²/2. Thus over n=1,…,N the total is (N²−16)/6+5+N/2. Subtracting from Nk+N(N+1)/2 gives the claimed count.
