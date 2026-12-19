# The tagged carry maximum has an exact triangular law

In the [tagged automorphism tower](https://github.com/eliottcassidy2000/math/blob/47635a9e0cc5b18be47d05c3e2bbeb17ad7d07c2/research/automorphism-tower-tagged-carry-limit-is-complete.md), take Haar measure on the completed product P. For each bank n and coordinate g_n let d_n be the least stage at which that coordinate belongs to the prefix stabilizer. For the first N banks write M_N=max_{n<=N} d_n and R_N=N−M_N. Then, exactly,
```
Pr(R_N >= r) = 2^(-r(r+1)/2),   0<=r<=N,
Pr(R_N >= r) = 0,               r>N.
```
The triangle is forced by independent suffix lengths 1,2,...,r in the last r banks, not by a fitted asymptotic. It quantifies the finite-window information underlying [Euler's transporter and Haar-null limit](https://github.com/eliottcassidy2000/math/blob/aa775c4cf37615c430d75eec3bca14eea92525b9/research/automorphism-tower-tagged-carry-exact-transporter.md).

## Independent depths and exact forgetting

The image of the all-zero leaf in bank n is a uniform binary word of length n, independently over n. Its initial zero-run length equals n−d_n and can be sampled as min(n,L_n) for independent L_n with Pr(L_n>=l)=2^(-l) at integer l>=0. Therefore
```
R_0=0,            R_(N+1)=min(R_N+1,L_(N+1)).
```
For R_N>=r the only nontrivial tests are in banks n>N−r, with respective zero runs at least 1,2,...,r. This proves the stated law. The untruncated triangular tail is stationary, since for r>=1 the one-step survival is 2^(-r) times the stationary tail at r−1.

This scalar update forgets initial states at an exact rate. Start the same clock at integers x<y and drive both with the same L_1,...,L_t. After t updates, the result from x is min(x+t, min_{j<=t}(L_j+t−j)), and similarly for y. They differ precisely when every L_j>=x+j+1. The total variation distance is therefore exactly
```
2^(-t x - t(t+3)/2).
```
This coupling gives the upper bound; the event that the state exceeds x+t attains it. Starting at 0, against the stationary law the distance is exactly 2^(-(t+1)(t+2)/2): the same event can occur only when the stationary initial state is positive, with probability 1/2, and then the common-driving test is unchanged. This is global mixing of a retained depth statistic, not a claim that the original automorphism tower mixes its coordinates.

For a finite box, the Haar fraction of the m-th stage is the same triangle with r=(N−m)_+. As one simple typical scale, the largest deficit R_N among the first X windows is asymptotic in probability to sqrt(2 log_2 X): use the triangle and a union bound for the upper estimate; for the lower estimate use floor(X/r) disjoint length-r blocks, whose respective events R_N>=r have exactly the triangular probability and are independent. Thus this finite observation has an explicit confidence scale even though no finite coordinate read certifies membership in the limit stage.

## Exact topological complexity of the lost condition

The actual omega-stage subgroup H=union_m P_m is dense and Haar-null, and is F_sigma since each P_m is closed. In fact it is F_sigma-complete under continuous reductions from Cantor space. In each bank choose a top swap h_n, with smallest stage n. Send a binary sequence x to the tuple with coordinate h_n if x_n=1 and the identity otherwise. This continuous map lands in H exactly for sequences with finitely many ones.

For completeness, finite support tests every F_sigma set in Cantor space: write one as an increasing union of closed sets F_m, and at each observed prefix length n let a_n be the least m<=n such that its cylinder meets F_m (or n+1 if none). The a_n are nondecreasing. They stay bounded exactly on the intended union, by closure of each F_m. Emit one bit when a_n increases; this is a continuous coding whose support is finite exactly on the union. Composing with the top-swap map proves the claim. The lost condition is a genuine boundedness quantifier on one address, even though every finite projection of H is surjective.
