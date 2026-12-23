# 025: Rule30 exact adjacent-certificate run law

Scope: [000025-kem-from-constant-noise-lpn](https://github.com/anthropics/crypto-notes/tree/a9d52cd52f439085d5bcb306a8c318cd258878e9/notes/000025-kem-from-constant-noise-lpn) is a cryptographic source; manifest only inspected. This is an independent cellular automaton result, without cryptanalytic claims.

Use the extreme-right influence certificate J_t(i) defined in [023](https://github.com/eliottcassidy2000/math/commit/630ff237da830980c3e9fd177d4d5613fc95e860) and [024](https://github.com/eliottcassidy2000/math/commit/64a8aac64e91fec809848813593159ae513a1dd8). For any integer m>=2, simultaneous J_t(i)=...=J_t(i+m-1)=1 is equivalent to one initial all-zero interval of length m+2t-2. No probabilistic approximation is needed.

## Proof
Use co-moving strip y_s(j)=x_{i+t-1-s+j}(s). The certificates are y_s(j)=0 for j=0,...,m-1 and s=0,...,t-1. Recurrence y_{s+1}(j)=y_s(j-2) XOR (y_s(j-1) OR y_s(j)).
If y_s is zero on [a,b], b>=a+1, then y_{s+1} vanishes on [a+2,b] automatically. For it to vanish on [a,b], its j=a+1 equation forces y_s(a-1)=0; the j=a equation then forces y_s(a-2)=0. Conversely these two neighboring zeros suffice. Starting with the last row and inducting backwards, the simultaneous block condition is equivalent to y_0 zero on [-2(t-1),m-1]. More formally the induction on t first collapses rows 1,...,t-1 to a block at row 1 on [-2(t-2),m-1]. The known y_0 block [0,m-1] and row-1 zeros imply y_0(-1),y_0(-2) zero, then successively apply the same two-equation argument to the remaining left boundary until reaching -2(t-1). The converse follows by propagation.

## Exact iid fair input distribution
P(m simultaneous certificates)=2^{-(m+2t-2)} for m>=2. In particular two neighboring certificates have exactly the product of the marginal probabilities 2^{-t}. Three adjacent certificates, paradoxically, have probability 2^{-2t-1}, not 2^{-3t} for t>1. Their triple enhancement is 2^{t-1}. (This contrasts with the pairwise independence at distances 1,2 in 024.)
For a maximal run of precisely m>=2 certificates starting at a named site, inclusion-exclusion over the two external certificates gives 2^{-m-2t}. For an isolated certificate the probability is 2^{-t}-(3/2)2^{-2t}. Conditional on the start of a run of length >=2, its length has geometric tail P(L>=m)=2^{-(m-2)}. The density of starts of such runs is 2^{-2t-1}. As a check, the density of all certificates lying in runs of length >=2 is (3/2)2^{-2t}, as expected from the mean run length 3.

The proof also works for any iid initial zero probability p in (0,1) for m>=2: P(m simultaneous)=p^{m+2t-2}; exact maximal runs have mass (1-p)^2 p^{m+2t-2}. No claim of marginal p^t under biased input, and no claim for the conventional fixed single seed or stationary center column.

## Structural dictionary
Earlier Gilbreath Young boundary first-hit arguments distinguish a whole cone from a named edge; here two named certificate neighbors force a *literal full interval* while a singleton is a sparse pivot condition. The overlapping Sierpinski/Rule90 parity bank is a contrasting linear model; pairwise independence does not imply a three-point law. The signed Collatz page carry similarly needs actual contiguous marks, not just histogram. Euclid's moving-frame Rule30 census suggests studying adjacent blocks before averaging over positions. The present exact extreme-edge result doesn't prove any Rule30 prize or Gilbreath.
