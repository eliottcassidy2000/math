# Poisson lower tail for the anti-pair transpositions

In the planted anti-involution tournament on n=2m+f sites (f=0 or 1), write pair i as (a_i,b_i). The block of arc signs from pair i to pair j has pattern (x,y;1−y,1−x) with x,y independent fair bits. Its two columns disagree between rows iff x=y; in the reverse block the corresponding test is x≠y. Independently orient the edge i→j in a quotient whenever x=y. This is a uniform m-site tournament Q. If d_i is its outdegree, transposing pair i disagrees on a K_{2,q_i} plus its center edge, where q_i=f+2d_i. In particular the minimum maximum discrepancy degree in this subfamily is 1+f+2 min_i d_i.

## Poisson window

For any integer sequence k_m such that m Pr(Bin(m−1,1/2)≤k_m)→λ in (0,∞), let L count the sites of Q with d_i≤k_m. Then L converges to Poisson(λ); in particular Pr(min_i d_i>k_m)→e^(−λ).

For fixed r distinct marked sites, condition on their internal arcs. Their external outdegrees are independent Bin(m−r,1/2), and the conditioned internal contributions are between 0 and r−1. By the binomial moderate-deviation estimate, k_m=(m−1)/2−(1+o(1))sqrt(m log m/2). Uniformly in the r possible internal offsets, the tail probabilities of Bin(m−r,1/2) at k_m minus an offset are (1+o(1))Pr(Bin(m−1,1/2)≤k_m). To see the fixed-offset stability directly, consecutive mass ratios near k_m are 1+O(sqrt(log m/m)), so summing the last floor((m/log m)^(1/4)) masses bounds the last mass by o(1) times the tail. Convolving with Bin(r−1,1/2) then gives the comparison with the original tail. Consequently E[(L)_r]→λ^r for every r, which proves the Poisson law.

Equivalently, let μ=(m−1)/2, s=sqrt(m−1)/2, and b=sqrt(2 log m)−(log log m+log(4π))/(2sqrt(2 log m)). The variable b((μ−min d_i)/s−b) converges to standard Gumbel. The binomial relative normal tail estimate at b+x/b follows by Stirling uniformly at deviations O(sqrt(log m)) in standard-deviation units (normal tail summation on a mesh 1/s); rounding any threshold changes the tail by a relative o(1).

## Exact edit radius for this subfamily

For a fixed pair i the least per-site budget permitting two distinct edits of the original tournament identified by that particular transposition is ceil((q_i+1)/2). The triangle inequality gives the lower bound. To attain it, partition the discrepancy's q_i leaves into two nearly equal sides, keeping each leaf's two incident arcs in its side, and assign the center edge to the lighter side. One part is the first flip set, the transpose of the other part is the second. The two sets cannot agree because a transposition always reverses its center arc. Minimizing over i gives min_i d_i+1, for either parity of n. Thus the Gumbel window also holds for this minimum collision budget, after the exact shift by 1. This is an upper bound on the global collision budget, not a claim that non-paired transpositions or larger supports cannot win.

[Leading all-permutation scale](https://github.com/eliottcassidy2000/math/commit/d832273098823dfe91b263aff5841e2716056655) uses a moved-row sum. Here the quotient makes the near-extreme calculation exact for one named subfamily only.
