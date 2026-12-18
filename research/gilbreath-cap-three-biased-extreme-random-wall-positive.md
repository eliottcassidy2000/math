# A positive random Gilbreath wall at every nontrivial extreme density

The [uniform cap-three census](gilbreath-cap-three-all-safe-words-and-positive-random-wall-density.md) gives positive limiting safety for iid uniform heights. The phenomenon is not confined to the uniform model. At each input choose a fair parity bit and, independently, mark it extreme with probability θ. The two bits specify a unique entry of {0,1,2,3}: the even/odd extremes are 0/3 and the even/odd interiors are 2/1. Choices at different positions are independent.

For **every 0≤θ<1**, the infinite left wall has strictly positive safe probability. For θ=1 the probability is zero. The proof is uniform in infinite length and gives a quantitative, explicit starter certificate. It is not a model of prime gaps.

## First-failure windows

At length N, let k be the first all-even parity fold, allowing the empty fold. For k≥1 the preceding parity row must be all odd, so the first k−1 parities are free and the rest are forced. The [all-depth extreme-window test](gilbreath-cap-three-alternating-layers-fibonacci-to-ten-step.md) says: the shallow boundary must pass, and every k-window must have apex 1; it has odd parity and fails exactly when it consists wholly of extremes.

A first failure at length N with k<N must therefore end in a wholly extreme k-window. Indeed the prefix of length N−1 has the same layer k. The shallow boundary and all earlier k-windows belonged to that prefix. When k=N the apex itself is odd, so the same assertion holds. When k=0 a first failure on an all-even parity word requires it to be zero except for its last entry 2: an all-even word is safe iff it vanishes, by the leftward march of its first nonzero.

The parity probability of layer k is 2^−(N−k+1). With no conditioning, the chance of a first failure at length N is at most
```
(θ/2)^(N−1) · (1−θ)/2  +  sum_(k=1)^N 2^−(N−k+1) θ^k .
```
Consequently the finite-prefix probabilities converge to their limit with upper error O_θ(2^−N) for θ<1/2, O(N·2^−N) at θ=1/2, and O_θ(θ^N) for θ>1/2. These are upper bounds in the biased cases, not matching asymptotics.

## An explicit positive cylinder

Prescribe the length-K starter (1,2,2,…,2), of probability ((1−θ)/2)^K. It is safe: at cap two an initial 1 protects this prefix (alternatively its first folded row is (1,0,…,0) and repeats). Its left parity at depth K−1 is odd, since the only odd input is its first, with Pascal coefficient 1. Thus every extension has first-even layer k≥K. Moreover a wholly extreme final window must start **after** the starter, so a first failure needs N−k≥K.

Conditioned on the starter, the probability of the layer-k parity test is at most 2^−(N−k): if k>K the starter lies wholly among the free initial parities, and if k=K it has already fixed one of the forced bits. The final k marks are still independent with probability θ^k. Summing all possible first failures gives
```
P(failure | starter) ≤ sum_(k≥K) sum_(N≥k+K) θ^k 2^−(N−k)
                     = 2^(1−K) θ^K/(1−θ).
```
Pick any K with the displayed expression less than 1. For θ=1 the input uses only 0 and 3, and any first nonzero 3 reaches the wall, so safety requires the all-zero infinite word, of probability zero. At θ=0 the limit is exactly 1/2 (a binary-height row beginning at 1 is safe, and beginning at 2 fails immediately).

The proof needs no assumption that a single finite first-even fold works for the infinite input. The layer is allowed to move with N. Its job is the probabilistic analogue of separating an eligible mark from an actual crossing.
