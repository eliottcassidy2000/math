# An all-even cut makes Gilbreath hidden-state rank exponential in horizon

The [zero-run dyadic forecast rank](https://github.com/eliottcassidy2000/math/commit/bd0c0b3678812b2b0cee900d3e56e325b474b45f) only reads histories consisting of zeros. The [Rule 30 cut-table calculation](https://github.com/eliottcassidy2000/math/commit/9c99c493be284a7b5b3895e962bc25838275cb4b) suggests the stronger experiment: allow all even histories and look across a single fixed cut. The [maximum-symbol gate and Pascal chart](https://github.com/eliottcassidy2000/math/commit/b41e23e5f524e286ca9b9f4b5fcbec93c56c6ec8) then give an exact answer on this subtable.

Let the iid cap-two input have odd mass p in (0,1), and let q=P(2 | even) be in (0,1) and different from 1/2. For every m≥1, **any hidden Markov model matching the first 2m outputs exactly needs at least 2^m states at the middle cut**, even allowing time-inhomogeneous transitions. No algebraic assumption on q or p. For fair parity this is compatible with the parity trace having a trivial one-state description. This concerns the iid model, not the arithmetic tape.

## Exact fixed-cut rank

Take the joint table of m-symbol pasts and m-symbol futures, restricting both words to the alphabet {0,2}. The first 2m outputs have even parity iff the first 2m inputs do: the parity Pascal map is unitriangular. Hence this entire block of the table is (1−p)^(2m) times the joint law for a binary XOR triangle on the divided raw bits, which are now independent Bernoulli(q).

Split those binary raw bits into A,B of length m. The past output is an invertible triangular transform of A. The future binary word is H A + J B over F₂, where J is triangular with diagonal one (one new bit at each time) and
```
              H_(i,j)=binom(m+i,j),  0≤i,j<m.
```
The consecutive-binomial matrix H is invertible even over the integers: replace each row i by the ith forward difference at the first row, via a lower-unitriangular row operation. The new entry is binom(m,j−i), zero for j<i and one on the diagonal. Thus, after permuting past row labels, the future conditional law in row c is the translate by c of the law ν of J B, with every c appearing.

The 2^m×2^m translate matrix is convolution on F₂^m. Its Walsh eigenvalues at characters v are
```
               ν̂(v) = (1−2q)^wt(J^T v).
```
All are nonzero. Multiplication by the diagonal of positive past probabilities and the overall factor (1−p)^(2m) does not change rank. Any d-state HMM factorizes the full joint table across the fixed cut with inner dimension d, including the indicated subtable. This proves the lower bound. For fair parity the whole table has exactly this rank, as shown next.

## Fair parity: exact upper bound at the same finite horizon

For p=1/2, define one canonical future law for every fixed even word w∈{0,2}^m. At each coordinate emit the letter of w with probability 1/2 and advance, or emit 1 with probability 1/2 and switch permanently to fair binary outputs. The law associated with the all-zero word is just fair binary output even before the switch. For a past with no odd output, draw w as its next m even-only outputs conditional on that whole block's inputs being even. The point of the first odd future input is independent of this auxiliary sample: one can draw an iid parity sequence and independent iid divided-even bits beforehand, using the latter only before the first odd. After the first odd the actual output is a fresh fair parity sequence. Thus the prescribed future law is the corresponding mixture of the 2^m canonical laws. A past containing a 1 is represented by the single all-zero canonical law. Hence the full table has ordinary rank and nonnegative rank exactly 2^m.

This supplies a time-inhomogeneous HMM at horizon 2m whose maximum width is exactly 2^m. Before the cut, retain at most 2^t active divided raw prefixes at t<m plus one closed-gate state. At the transition crossing the cut, emit as usual then sample the m-letter canonical label using that updated prefix; if the gate closed use the all-zero label. After the cut store the unused suffix of the sampled word; on a 1 discard the rest and move to the equal-length all-zero label. None of these widths exceeds 2^m. This is finite-horizon optimal, without claiming the same constant for a clockless homogeneous implementation.

## Approximation: polynomial state cost, not a zero-run label bound

The same matrix has smallest singular value at least
```
    [ (1−p)^2 · min(q,1−q) · |1−2q| ]^m = B0^m .
```
The convolution is diagonalized by the unitary Walsh transform and its smallest modal magnitude is |1−2q|^m. The diagonal past factor has minimum min(q,1−q)^m. A model whose first 2m outputs have joint TV distance at most ε changes the cut subtable by operator norm at most 2ε (bound by the sum of absolute entry differences). So if 2ε < B0^m it still needs 2^m states. For approximating the entire sequence law in TV, choose m just below log(1/(2ε))/log(1/B0): the number of states is at least a constant times (1/ε)^(log 2 / log(1/B0)). This is much stronger than the rational determinant tolerance from zero-only histories.

For fair parity p=1/2 an explicit full-process upper bound uses at most 2^L states where L satisfies 2^(-L)≤ε. Before the first odd input simulate the divided raw bits and store the whole prefix for at most L outputs. The pre-odd states are strings of lengths 0,…,L−1. Upon the first odd output, switch to a single fair binary-output state forever: conditioned on the already read input, later uniform parity outputs are fresh fair bits by triangularity, and height 2 cannot recur. If no odd input has arrived after L outputs, move to that same fair state anyway. The two processes can be coupled to agree except on this event of probability 2^(-L). Thus for fixed biased q the full-sequence approximation cost is bounded between two positive powers of 1/ε. This agrees with, but is not the same task as, logarithmic deterministic forecast labels on the restricted zero-run histories.

For H the forward-difference check is exact at every m; in particular its rank comes from retaining all even histories, not from a larger forecast lag after one marked history. The algebraic exceptional biases for a *single scalar* phase observable therefore do not affect the full cut-table result.
