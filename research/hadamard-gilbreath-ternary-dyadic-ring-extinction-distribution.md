# A dyadic ternary difference ring has an exact extinction distribution

[The dyadic deadline](https://github.com/eliottcassidy2000/math/blob/f781d731da23bfcda4aa3d020600940f7e75ed7f/research/gauss-gilbreath-cap-two-periodic-exact-extinction.md) is sharp for the cyclic adjacent absolute-difference operation on {0,1,2} of length N=2^k. Here is the exact count at every tick and its large-ring limit.

Write S for cyclic shift and D=1+S over F₂. For 0≤t≤N let W_(N,t)(x)=Σ x^wt(p), summing over the kernel of D^t. Start with W_(1,0)=1, W_(1,1)=1+x. For N=2M,
```
W_(N,t)(x) = W_(M,t)(x²),                                  t≤M;
W_(N,t)(x) = (1+x²)^M W_(M,t−M)(2x/(1+x²)),                t≥M.
```
For t≤M every extinguished parity is already in ker D^M, hence its two halves agree since D^M=1+S^M. The remaining condition runs on the half ring, with each one counted twice. For t≥M, the first M steps give the XOR of the two halves repeated; a 0 coordinate in this XOR has preimage weight polynomial 1+x², and a 1 has 2x.

For a nonzero parity word p there are 2^(N−wt(p)) ternary words realizing it and the extinction time is its parity extinction time. The all-even parity word must instead be tested after dividing by two. Since nullity D^t=t (use x^N−1=(x+1)^N), exactly 2^t all-even words qualify. Thus the number of words extinct by tick t is
```
2^N [W_(N,t)(1/2)−1] + 2^t.
```
In particular precisely (3^N−1+2^N)/2 words take the full N ticks.

For independent uniform ternary inputs, write H_N for the extinction time. For each fixed integer j≥0, Pr(N−H_N≥j) tends to 2^(-j). Indeed take a fixed dyadic m≥j, m dividing N for all large N. The parity at tick N−m is the repeated length-m word obtained by XOR down the residue classes modulo m. This follows from (1+x)^(N−m)=Σ_(r=0)^(N/m−1)x^(rm) in F₂. Its bits are independent and each has bias from 1/2 equal to (1/2)(1/3)^(N/m). In the limiting fair m-bit word, the last m−j steps extinguish a fraction 2^(-j). The all-even exception has probability (2/3)^N and vanishes. Quantitatively the total probability error for fixed j is at most (m/2)·3^(-N/m)+(2/3)^N. Thus the unused part of the sharp deadline has a geometric limit, even though the raw initial parity is biased.

Scope: a cap-two cyclic difference model, not a periodicity assertion for prime gaps.
