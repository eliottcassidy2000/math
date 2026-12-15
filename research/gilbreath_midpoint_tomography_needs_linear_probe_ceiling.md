# The hidden block needs a linear-height probe to be fully recoverable

Use [Hadamard's exact warm-probe threshold](https://github.com/eliottcassidy2000/math/blob/9afbee3979eaecc63de2075a3283811a1868feb0/research/gilbreath-midpoint-first-hot-probe-binomial-shield.md). Start with r independent 0/4 entries, then the common midpoint 2, then a shared suffix. In one experiment, start again from this same hidden state, append any finite 0/4 prelude, and make one even-height probe x. Read the value just after the marked 2, not the last apex. Prelude lengths and the number of experiments are unlimited. How high must the probe ceiling be to identify all 2^r hidden states?

**The required ceiling is Θ(r).** A ceiling 4r+6 with r+1 experiments always works. No sublinear ceiling works, even with unlimited adaptive experiments and unlimited binary preludes. The exact minimum for two hidden bits is **10**, using **two** experiments.

## Separate the phase transform from the prelude weight

Use binary coordinates on the 0/4 prefix. The generating series of a right edge is E(z). Appending a single binary label b transforms this series to (b+zE(z))/(1+z). Therefore after t binary appends,
```
E_t(z) = (N(z)+z^t E_0(z))/(1+z)^t,   deg N<t.
```
For t=0 take N=0. Let G(z)=Σ_(j<t) g_j z^j be the right edge of the prelude alone. The t new shallow entries are exactly G. Since N is the lower part of (1+z)^t G, the hidden normalized vector H in length r moves to
```
H' = (1+z)^(-t) (H + P) mod z^r,
P_i = Σ_(j<t) g_j binom(t,j−i) mod 2,  0≤i<r.
```
Here a binomial coefficient with negative lower index is zero. The midpoint argument depends on the two counts s=weight(G), k=weight(H'). If x=4u+6 or x≤4u+6, a probe can give its non-flat response only when s+k≤u. Otherwise the value just after the 2 is the same for all such states. This is exactly the strict threshold x>4(s+k)+4 from the warm-probe theorem.

## Why arbitrarily long adaptive preludes cannot avoid the height cost

Let Q be the least power of two at least r. The linear map (1+z)^(-t) modulo z^r depends only on τ=t mod Q. For a fixed τ, all individual spike vectors (binom(t,j−i))_(0≤i<r), allowing any prelude length t and any j<t, occupy **at most 4Q** possibilities. Indeed choose j mod Q. In the subtraction j−i, the high part is either floor(j/Q) or one less. Lucas gives two Boolean masks according as those two high parts are submasks of floor(t/Q); the low factors are determined by τ. This gives four masks for each of Q residues. A negative high index supplies zero.

If a probe can be non-flat, a prelude of weight s requires transformed weight k with s+k≤u. Its P is a chosen subset of at most s distinct spike vectors, because repetitions cancel. Thus the number of hidden states that *any* probe of ceiling 4u+6 can ever see non-flat is at most
```
Q Σ_(h+k≤u) binom(4Q,h) binom(r,k)
  = Q Σ_(j≤u) binom(4Q+r,j).
```
To obtain a state from a choice, invert its linear map and subtract P. A state outside the union gives the flat answer for **every** permitted probe; adaptive choice cannot separate two such states. For example, if u≤floor(r/16) and r is large, the bound is at most 2r·(144e)^(r/16), which is o(2^r). Use Q<2r and the standard binomial tail bound Σ_(j≤u) binom(n,j) ≤ (en/u)^u for u≤n/2, with u=0 separate. This proves the linear lower bound without a model for the distribution of the actual prime heights.

## Matching linear upper bound and the two-bit example

First use the empty prelude at x=4r+6 to read weight(H) exactly. For each j<r take a prelude of length Q whose right edge has a single spike at j; it exists since the binary prelude-to-edge map is bijective. At t=Q the linear map is identity mod z^r, and the displayed binomial expression gives P=z^j exactly. At ceiling 4r+6 with s=1, the midpoint output distinguishes all r+1 weights: the weights through r−1 are strictly separated and weight r alone gives the flat remainder. Comparing weight(H XOR z^j) with weight(H) gives the j-th original bit. This uses r+1 experiments.

For r=2 and ceiling at most 8, only s=0 can give a non-flat answer, and only k=0 then does. An all-zero prelude leaves P=0 and the linear map invertible, so every nonzero hidden state is observationally equivalent. At x=10, both the empty prelude and the one-letter all-zero prelude read their full Hamming weights. The latter sends (u,v) to (u,u XOR v). Their two weights distinguish all four states. A single experiment can never distinguish all four, because every response has only the three possible Hamming-weight classes.

These are exact statements about the named midpoint observer on resettable synthetic experiments. They do not claim the probes are prime-row values, that a downstream apex preserves the midpoint output, or that every actual collar has an arbitrarily long independent block.
