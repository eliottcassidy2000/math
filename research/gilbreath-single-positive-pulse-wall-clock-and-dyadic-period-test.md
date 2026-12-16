# One positive pulse specifies the first reheat and a whole dyadic wall clock

The [two-interface cap-eight construction](https://github.com/eliottcassidy2000/math/blob/23b24e8c18944635bfb833a35fa68c8f959c11a6/research/gilbreath-cap-eight-unbounded-post-reset-pascal-periods.md) gives unbounded periods with immediate reheat. A single movable pulse instead gives the first reheat at **any chosen depth n≥3**, with exact period **2^ceil(log₂ n)** thereafter, already periodic from the reset at depth two. No larger cap or intervening run of 8s is required.

## Complete scalar law for the pulse

Take the positive even tail a_1=4, a_n=8, and a_i=2 at every other site, with n≥3. Every initial odd anchor in {1,3,5,7} gives 1 after two taps, as in the [ordered reset](https://github.com/eliottcassidy2000/math/blob/58b5d9eed8a881e315679f3b420101df2e7156d3/research/gilbreath-cap-eight-ordered-two-reset-and-wall-machine.md). Put m=n−1. For depth t≥2 the height is 1+2c_(t−1), where
```
c_u = 1 iff (u & m) = m and (m is odd or u is even).
```

After the first difference, the interior's first value is 2, and farther right there are exactly two adjacent height-six pulses at sites n−1 and n on zero background. Their XOR evolution is exact. At time a in that row, the input to the first even coordinate is six iff binom(a,n−3)+binom(a,n−2) is odd, and six toggles that coordinate between two and four. Summation gives its bit b_a=binom(a+1,n−1) mod 2. This is the [Lucas pulse pricing](https://github.com/eliottcassidy2000/math/blob/9757a99a5b82662a5ceb57150604a86abe42f33a/research/gilbreath-positive-collar-exact-pulse-price.md) mechanism, with the change that two adjacent sources telescope into one Pascal coefficient. Folding the odd wall gives c_(a+1)=b_a(1−c_a), with c_0=0. If m is odd, b's ones are isolated and each reaches c. If m is even, each run of ones starts at an even positive address u and has even length 2^v₂(m). The output keeps the first and then every other one in the run. This proves the scalar law.

The first permissible u is m, so the first reheat is exactly depth n. The least period is the next power of two at least n: call it P. The output is P-periodic; at u=m it is one, but at u=m−P/2 the leading required bit is removed, so it is zero. Thus it cannot have period P/2. This also explains precisely which phase the scalar wall retains, in contrast to the [fixed Pell observer](https://github.com/eliottcassidy2000/math/blob/0a009edbc4551490c909273afb5fb9a2bd709694/research/collatz-pell-dyadic-one-coordinate-observer-periods.md): here the potentially erased low bit does not erase the most significant pulse address.

## General finite-tail period test

For any bounded nonnegative integer tape constant from some index on, a single difference step gives finite support. Updating a cell then depends only on its own old value and its right neighbor. If that neighbor has settled to period Q, sample the left cell every Q steps. The stroboscopic map is a composition of folds x→|x−e| on a finite integer interval, each 1-Lipschitz. On any cycle, every pairwise distance must be retained (it cannot decrease and then increase around a closed cycle). A finite subset of a line has only the identity and reflection as isometries. The sampled cell thus eventually has period at most two, and induction from the constant rightmost supported cell makes **every eventual period a power of two**. If there are W finitely supported coordinates after the first difference, the entire row has period dividing 2^(W−1) for W≥1; do not assume the bound is sharp. This triangular distinction is important: there is no such product ordering in a generic periodic spatial ring.

One can test the actual doubling locally on the two sampled heights. A strict intermediate folded driver between their lower and upper heights reduces their distance, so no doubling cycle can pass that test. Otherwise the separation is preserved and a period doubles exactly when an odd number of the Q folds reverse their order. This is a reflection test on two actual heights, not merely on the parity of the driver word.

## Exact cap-two comparison

At any time with finite support and cap two let q be the rightmost nonzero index and j the rightmost odd index (j=−1 if there is none; indices start at zero). The least eventual period of the entire row is exactly the next power of two at least max(j+1,q−j), with the zero row assigned period one. For i≤j, sufficiently late descendant intervals include that last 1, so the [maximal-colour lemma](https://github.com/eliottcassidy2000/math/blob/449d1f2769dfd4410faec4918ea37ab25f6ea51a/research/gilbreath-cap-four-maximal-colour-and-odd-wall-reset.md) excludes 2 there. Their values are then literally the propagated parity layer. At i>j, normalization by two gives a separate pure binary Pascal strip. On a right-zero binary strip the map I+S has (I+S)^(2^k)=I+S^(2^k) over F₂; the rightmost nonzero index in the strip determines the first exponent at which S^(2^k) kills it. This gives the two block lengths, and their periods are powers of two, so the larger one governs. It is stronger than the general exponential width bound for this cap.

## Checks, and a finite cap-eight width census

Direct pulse replay for every n=3,…,130 checked 23,120 wall values and the failure of half-period. Exact finite transition-graph enumeration also gives the largest admissible period for positive cap-eight tapes with at most n nonconstant prefix positions and a two-step synchronization:
```
n                     1  2  3  4  5  6  7  8
maximum wall period   1  2  4  4  8  8  8  8
```
Enumerate the n positive even inputs (each 2,4,6,8) and the eventual constant in the same set. Two-step synchronization requires first input 4 and second input 2 or 6, by the cap-eight exact driver table. Apply one difference; the remaining state has a wall in {1,3,5,7}, n even entries in {0,2,4,6,8}, and a permanent boundary zero. Visit all 4·5^n states in this functional graph and label each by the least period of the wall on its terminal cycle. The witness supplies next-power-of-two periods at every n≥3, but equality with the maximum beyond this finite census is open here. None of these capped synthetic constructions describes the actual leading-prime wall.
