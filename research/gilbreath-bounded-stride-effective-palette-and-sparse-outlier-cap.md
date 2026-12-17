# Effective bounded-stride prime cap, with sparse outliers

The [compact-stride theorem](https://github.com/eliottcassidy2000/math/blob/70907fd3c73e70422ec3dc9f497946b551de8779/research/gilbreath-real-stride-fixed-slope-uniform-prime-window-bound.md) removes prime-height dependence using a locally stable wheel. The [sparse outlier bound](https://github.com/eliottcassidy2000/math/blob/923291fed6e5294f5c8b7617ad0068f7d3a3789b/research/gilbreath-real-stride-prime-run-sparse-outlier-bound.md) and [admissible palette compression](https://github.com/eliottcassidy2000/math/blob/24989967aacec0f18d9a6093211ddb5f8d84f0da/research/gilbreath-offset-palette-admissible-tuple-width-exact-wheel.md) let that constant be made effective and uniform over all offset lists of a given size. The key is to fix one rational approximation **before** counting the length: carry breaks then cost a controllably small fraction of the entire run, even if outliers are arbitrarily numerous.

Fix E⊂Z with cardinality K≥1 and let U be the largest cardinality of a subset of E that misses at least one residue at every prime. Let 1≤α≤A, L=log(2A), and consider M checkpoints, all primes, with
```
P_j = floor(β+jα)+e_j,   e_j∈E
```
at all but at most T indices j∈{0,…,M−1}. The exceptional indices may be arbitrary. If all primes exceed C_K L then
```
M = O_K(L^(2U) + T L^U).
```
Neither the bound nor the small-prime threshold depends on the prime height, β, the positions of the offsets, or the number of exceptions hidden in the logarithm. Constants depend only on K. In particular a fixed stride range and fixed palette cardinality give an effective O_K(T+1) cap.

## Proof

Let W be the product of primes through K (empty product 1). Set N to a sufficiently large constant, depending only on K, times L^U, rounded up (and at least 2W). Dirichlet gives b≤N and an integer a with |bα/W−a|≤1/N. Since α≥1, a≥1. Partition all indices by j=r+bk, 0≤r<b. On each class,
```
floor(β+jα) = W a k + floor(β+rα+W k δ),
δ=bα/W−a.
```
The slowly moving floor is monotone. If its class contains m_r indices, it splits into at most 2+W m_r/N contiguous constant pieces, including the case of zero drift. Summed across b classes this is at most 2N+WM/N pieces, no matter how large M is.

On one piece, the intercept u is constant and Wa is divisible by W. The offsets that can still be prime are exactly those not excluded by the frozen phase modulo any factor of W. Their set is admissible since the marked phase witnesses a missing class for every prime ≤K, and a set of at most K points cannot fill a larger prime. Thus at most U offsets survive. If none survives, the entire piece consists of outliers.

Otherwise choose U distinct primes outside W not dividing a, using a separate one for each surviving offset. The elementary primorial estimate (or the prime number theorem) gives these primes at most C_K log(2Wa)≤C'_K L, because Wa≤AN+W and U≤K. CRT gives a bad residue for k modulo their product D, with D≤C''_K L^U. Every index in that residue must be an outlier: its checkpoint is divisible by a smaller prime irrespective of the surviving offset. Every interval of m indices has at least floor(m/D) such bad indices. Thus a piece with t exceptions has length at most (t+1)D. Sum over pieces to get
```
M ≤ C''_K L^U (T + 2N + WM/N).
```
Choose the constant in N large enough that the last term is at most M/2. The choice is possible uniformly because log N grows only logarithmically in that constant while N grows linearly, and L≥log 2. Absorb it to obtain the asserted cap, with each exception charged exactly once.

For the Gilbreath application this is a bound on already-marked checkpoint representations only. It does not derive a finite cumulative palette or a sparse-exception model from hot/cold colors. It remains useful with a growing slope bound A much smaller than the prime height, and replaces the compactness constant when A is fixed.
