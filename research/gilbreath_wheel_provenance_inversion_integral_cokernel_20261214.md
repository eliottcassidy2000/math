# Joint prime-wheel reads recover provenance with an exact integral defect

Combine [Shannon's partial wheel](https://github.com/eliottcassidy2000/abstract-structures/blob/4b0ac6092da7391abd9401e773b60c73f6e45554/cards/marked-ray-escape/gilbreath-geometric-partial-wheel-count.md), [Weil's Laurent provenance](https://github.com/eliottcassidy2000/math/blob/ac4b7906b3025eaf48b2f4c6bf93554b4260b249/research/gilbreath_laurent_provenance_shared_fold_20261214.md), and [Euler's pair energy](https://github.com/eliottcassidy2000/abstract-structures/blob/8c7e147eccf1e92acd46c5725fb69f24b374c386/cards/marked-ray-escape/gilbreath-shared-driver-pair-energy.md). Marks below are sign-word indices (or any fixed marked affine reparametrization), not assumed prime observations. For squarefree W, let f(t) be the residue histogram of original seeds arriving at an apex, folded mod W with multiplicities. At common wheel phase a the admissible count is
```
C(a)=Σ_{t mod W} f(t) 1[gcd(t−a,W)=1].
```
This is precisely reduction of the Laurent provenance to the W-clock, followed by a fixed linear rule.

## Exact inverse, denominators and lattice

Via CRT the wheel matrix is the tensor of J_p−I_p over p|W, where J_p is the p by p all-one matrix: in each coordinate only the forbidden equality t=a is removed. Each local inverse is J_p/(p−1)−I_p. Thus all common-phase counts determine f exactly over Q, and the smallest common denominator of the inverse is **φ(W)**. Upper bound follows by tensoring the displayed inverses; sharpness follows from an entry differing at every prime, exactly 1/φ(W). No denominator bound follows for a smaller subset of phases here.

The Smith equivalence of J_p−I_p is to a diagonal with p−1 ones and a final p−1: its cokernel relations identify all generators by subtraction, and the remaining relation is (p−1)e=0. Tensoring the unimodular basis changes gives an integral diagonal presentation (not necessarily in divisibility order). For a subset S of primes, entry ∏_{p∈S}(p−1) occurs with multiplicity ∏_{p∉S}(p−1). In particular the index is
```
[Z^W : wheel image] = ∏_{p|W}(p−1)^(W/p).
```
For W=231 the inverse denominator is 120 and the index is 2^131·3^33·5^21. Thus retaining every phase repairs the rational information completely but does **not** make every tuple of phase counts integrally realizable; the mismatch is computable before reconstructing all seeds. Invertibility also proves C is constant iff the seed histogram is constant on the W-clock.

## Joint reads and the second moment

A single **common** uniformly random phase admits both marks t,s with probability
```
K(t−s)=∏_{p|W} (1 − (1 if t=s mod p else 2)/p).
```
More generally a finite set of marks is jointly admitted with probability ∏(1−ν_p/p), where ν_p is the number of distinct marked residues. Proof: all marks share the same forbidden phase coordinate at p; it must avoid their union. CRT makes the phase coordinates, not the seed indicators, independent. Accordingly the mean retained pair energy and the mean spent fold energy are obtained by multiplying *each labeled pair's* energy or loss by K(t−s). This remains exact after height mergers because the original marks are kept; there is no factorization into products of unrelated height marginals.

For unnormalized finite Fourier transforms, the exact variance of C under uniform a is
```
Var C = W^(−2) Σ_{k≠0} |f_hat(k)|² |c_W(k)|²,
c_W(k)=∏_{p|W} (p−1 if p divides k else −1).
```
The product follows from the local Fourier response of the unit indicator (or the tensor inverse above), and Parseval gives the identity. With depth-nine full index interval 0,…,511 and W=231, counts 264,265,266,267,268,269 have multiplicities 10,54,113,42,10,2. The exact variance is 14926/17787. This is a census of shifts, not a prime distribution claim.

## Marks and scope

The full [distinct apex codebook](https://github.com/eliottcassidy2000/math/commit/eeae3e71e8bf5071c57e99479e74be6b29cec72c) may attach only one original mark to an apex; the inverse works without that restriction. If a construction allows only a restricted set of common offsets, it supplies only those rows of the matrix; none of the full-phase conclusions asserts that the missing rows are observed. Nor does any of this promote admissible templates to actual consecutive primes; that realization still uses Dickson in the cited codebooks.

Three earlier routes with different mechanisms: [Walsh normalization bill](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/frobenius-branch-collapse-and-walsh-bill.md) for reading an integral tensor index; [reflected reciprocal error carry](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/riemann-reflected-error-carry.md) for exact squared magnitudes after relative phases; and [marked eigenpoint return counts](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/marked-ray-escape/quadratic-frobenius-even-cycle-index.md) for recovering an original marked inventory from action-dependent counts. This is a concrete finite gluing lattice with a same-frame integral defect, not an absolute shtuka or Gilbreath proof.
