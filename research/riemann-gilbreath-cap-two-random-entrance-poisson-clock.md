# Uniform entrances cool a logarithmic factor earlier than uniform outputs

Use cap two and the constant-one moving boundary: (Tx)_j=|x_j-(Tx)_(j−1)| with (Tx)_0=1. Draw entrance coordinates independently with P(x_j=1)=p, and P(x_j=0)=P(x_j=2)=(1−p)/2, fixed 0<p<1. Write P_(n,t) for the probability T^t x is still hot (some 2). If n2^(−t) tends to s in (0,infinity), then

    P_(n,t) → 1−exp(−s p(1−p)/(1+p)).

For a uniform ternary entrance p=1/3, the exponent is s/6. Thus the entrance transition is at log₂ n, versus 2 log₂ n in the [uniform distinct image model](https://github.com/eliottcassidy2000/math/blob/5b6d0afe6e50daa3bc79c4eddc183cac3f961d23/research/riemann-gilbreath-cap-two-rare-hot-block-window.md). The old worst deadline is n in either picture. Endpoint limits s=0,infinity follow from monotonicity in time, first comparing with dyadic scales at fixed arbitrarily small or large constants (rounding changes these constants by at most a factor two).

## Parity and marks

Let y be the final parity, x now denoting entrance parity. For positions j>t,
```
x_j = sum_{r=0}^t binom(t,r) y_(j−r) mod 2.
```
This is obtained by reversing the first difference of the parity at each time. At small j the boundary amounts to a fixed affine offset; the map remains lower triangular with unit diagonal and each new y_j is a fixed function of the past XOR the independent x_j.

An even entrance slot keeps its mark (value 2 rather than 0) exactly while subtracting the contemporaneous feeder parity zero: a binary feeder 1 erases that distinction, and no 2 can be newly created from an entrance 0 or 1. Equivalently its own parity is zero at every time. Reverse the parity first-difference: if the final run has reached t+1 zeros then all those traces at this slot are zero. Conversely if its traces all vanish then the successive backward differences vanish; the triangular binomial equations force the t+1 most recent final bits to be zero, or force incompatibility at the fixed left boundary if the slot is in the first t columns. This is the constant-boundary case of [the general cap-two fiber test](https://github.com/eliottcassidy2000/abstract-structures/blob/134e891a66a312a97f73868c4d955458431027a0/abstract-concepts/gilbreath-cap-two-sparse-clock-all-iterate-fibers.md). Thus conditionally on the parity path, every slot at or beyond the (t+1)st zero of a run independently retains its mark with probability 1/2.

## Stationary launch and thinning

At j>t the last t parity bits form an affine binary shift register, driven by the independent Bernoulli-p innovations. Its transition for either fixed innovation is a bijection: the lag-t coefficient is 1. Hence its stationary distribution is uniform. Under stationarity the probability of a 1 followed by t+1 zeros is 2^(−t) p(1−p), since the first t bits cost 2^(−t), the next zero forces innovation 1, and the last forces innovation 0. After launch, each extra zero requires innovation 0. The number L of eligible slots in that run (including launch) thus has P(L=k)=p(1−p)^(k−1), k≥1. The chance of at least one mark in the run is 1−E 2^(−L)=1/(1+p).

## Poisson justification

Put q=max(p,1−p)<1 and rho=|1−2p|<1. Any prescribed word of r future parity bits has conditional probability at most q^r. In a block of t transitions the map from innovations to the output state, given the start state, is triangular invertible. Hence each nontrivial character of the output has conditional absolute mean at most rho. The deterministic state map is invertible, so after bt steps all such expectations are at most rho^b. Parseval gives worst-case distance to stationarity at most 2^(t/2) rho^b/2 (if rho=0, one block is enough). For t=Theta(log n), pick g=O(log² n) so gaps g mix with error o(n^(-3)). Truncate the part of a run after its launch at M=O(log n) so the chance any truncated run changes the answer is at most n(1−p)^M=o(1).

For an explicit independent-block argument, use blocks of length floor(sqrt n) separated by discarded gaps of length 2g, large enough to contain the launch and mark observation windows. Also discard g at the initial boundary and a terminal O(log n) margin for complete windows. The initial burn-in contains O(g) starts of a run of length at least t+1; each is bounded by q^(t+1), so they matter with probability o(1), including a run at the very first column. The other discarded starts are o(n) and individually have probability O(1/n) by mixing (terminal starts can be bounded by extending the infinite input). Under stationarity distinct launches at distance at most t+1 cannot both occur, because the later 1 would lie in the earlier zeros. If the distance is t+2 to O(g), condition on the first launch; the second needs at least t+1 new specified parity bits, hence the pair probability is O(2^(−t) q^(t+1)). The sum of these near-pair probabilities over all blocks is O(g q^t)=o(1). Far pairs within the same blocks use mixing and cost O(n^(-2)) each, with total O(n^(-1/2)). Thus a block's chance of any marked launch differs from the sum of its single probabilities by errors summing to o(1). Mixing across the gaps couples all blocks to independent stationary blocks with total error o(1). Their event probabilities have maximum o(1) and sum →s p(1−p)/(1+p); the independent rare-block law finishes the result.

This is an iid entrance theorem for the synthetic strip only; it does not assert iid prime gaps, an actual prime launch or an estimate at the prime-2 wall.
