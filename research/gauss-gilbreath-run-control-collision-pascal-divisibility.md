# A local Pascal divisibility law for colliding cooling controls

In the [cap-two weighted-fiber model](https://github.com/eliottcassidy2000/math/blob/83249884c2c1d38fb14fe9edb2584a2d8d14128b/research/gauss-gilbreath-cap-two-multi-iterate-weighted-fibers.md), each initial even run has one binary control prefix of length t that keeps it alive. Let p_i be the initial parity at site i, indexed starting at 1. For two run starts i<j, their control prefixes agree through t steps exactly when
```
(1+x)^t divides sum_(i<k<j) p_k x^(k-i-1) in F2[x].
```
Equivalently group all run starts by their ordinary prefix polynomial sum_(k<=i) p_k x^(k-1) reduced modulo (1+x)^t. No simulation of a separate time board for each run is needed. For dyadic t, the modulus is x^t+1, so each prefix signature is just one bit per spatial residue mod t.

**Proof.** Apply the unique control for i. All updated parities at i are zero, so the segment immediately to its right evolves under zero-boundary prefix XOR, independently of everything left of i. Put L=j−i and write its initial vector as a=(p_(i+1),...,p_j), with a_L=0. If S denotes the shift toward larger indices, the time operator on the segment is T=(I−S)^(-1). Let u mark time. The ordinary time series of the last cell is
```
e_L^T (I−uT)^(-1) a
 = u(1−u)^(-L) sum_(ell=1)^(L−1) a_ell (1−u)^(ell−1).
```
To check it expand ((1−u)I−S)^(-1)(I−S) using the nilpotency of S; the last initial value is zero. The first t updated parities vanish iff the polynomial sum has a zero of order at least t at x=1, since x=1−u and the denominator is a unit. This is exactly the condition for the same control to keep j alive. Multiplication by any power of x is invertible modulo (1+x)^t, which gives the prefix signature version.

For distinct initial runs the interval polynomial is nonzero: they have at least one intervening odd position. Its degree is at most j−i−2. Therefore two runs closer than t+2 sites *cannot* have colliding survival prefixes at depth t. The threshold is sharp: pick the intervening coefficients of (1+x)^t and leave a zero at each endpoint. At t=3 this is the parity patch 0,1,1,1,1,0. The two runs share exactly the first three control bits and then separate. This gives an exact named spatial scale for collision, not just a bound on how many distinct words a trie has.

Write w_s for the total length of the runs sharing signature s, and E for the sum of these lengths. With a uniformly random t-bit control, the surviving integer information has distribution: take w_s with probability 2^(-t) for each occupied signature, otherwise zero. In particular its mean is E·2^(-t) and its variance is 2^(-t) sum_s w_s² − E²·4^(-t). This averages over controls for a fixed entrance parity, not the recent [iid entrance law under constant-one control](https://github.com/eliottcassidy2000/math/blob/ea0957866f58a8ce07c3523a90dec5d6827e8450/research/riemann-gilbreath-cap-two-random-entrance-poisson-clock.md). Neither law is an assumption on the actual prime tape.

Checked 168,960 pairs of run-start/depth observations, all initial parities through width 12 and t through 6. Replay method: compute each start's control by choosing the newest bit to make that start zero, and compare equality to the binomial expansion of the interval polynomial at 1. Archive lenses: [finite and continuous phases](https://github.com/eliottcassidy2000/math/commit/6f7ba09a57e7a53e1d3936ff91bfd6026fd5b2aa) motivate the explicit local phase ring; [hidden overlap bits](https://github.com/eliottcassidy2000/math/commit/81291d93b96f67da9c1a5de15e47919a8fa4e5e3) motivate keeping the interval difference, and [the marked-log cycle ideal](https://github.com/eliottcassidy2000/math/commit/61910b6f746f9340f07495ee7c5e9a3039ba173d) suggests converting equality of two whole reports into a zero of one named transition expression.
