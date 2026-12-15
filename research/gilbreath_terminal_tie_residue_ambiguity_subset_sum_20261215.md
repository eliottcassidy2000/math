# A named first tie and one terminal residue have an NP-complete ambiguity test on positive tapes

[Littlewood's residue decoder](https://github.com/eliottcassidy2000/math/blob/70c80a27111c108dc9acdfc291415f842cf61429/research/gilbreath_first_tie_terminal_residue_precision_20261215.md) isolates every tested actual prime endpoint with one residue mod 193 once the tie is supplied. This note separates a general complexity barrier from that finite prime observation.

**Problem.** Given a finite increasing integer prefix starting 2,3, a reference positive even final gap, its first right-edge tie address, and a binary-encoded modulus, ask whether a *different* positive even terminal gap has the same first tie and residue. Even with the reference gap supplied and the modulus a known power of 193, the problem is NP-complete. The reduction is parsimonious for the number of alternatives, so counting the alternatives is #P-complete. The arbitrary tape is not required to be prime, and the modulus is not fixed at 193.

## Free inverse branches with controlled residues

Take a [Subset Sum](https://www2.seas.gwu.edu/~simhaweb/champalg/tsp/papers/KarpOriginal.pdf) instance with positive weights w_1,...,w_n and target T>0. Adjoin a single special weight T, so there is always a known subset of sum T (the special singleton) and every other solution uses only original weights. Let M be the least power of 193 greater than the augmented sum. Build positive integers c_1,...,c_d, d=n+2, with residues modulo M respectively 0,w_1,...,w_n,T. Build from the right; if S is the sum of already chosen drivers use
```
c_i = intended residue + M(1+floor(S/M)).
```
Then c_i>S, and each number has O(d+log M) bits.

Consider the half-gap recurrence x_i=|x_(i−1)−c_i|. Prescribe x_d=0. Reading backward, x_(d−1)=c_d, and every earlier choice c_i±x_i is positive because c_i exceeds the sum of the remaining drivers. Therefore every such inverse branch has the **first** zero at d. The initial values are exactly
```
x_0 = c_1 + Σ_(i=2)^d ε_i c_i,   ε_i ∈ {−1,+1}.
```
The sign of each term is independently assignable: multiplication of the successive inverse signs is bijective on sign strings. Strict dominance makes each signed sum unique. Use as reference x_* = Σ_i c_i−2c_d, the gap selecting just the special weight for its negative term. Now x_0≡x_* mod M exactly when the weights of the negative terms sum to T: 2 is invertible mod M and all subset sums lie in [0,M−1]. The x_0≠x_* solutions are therefore in bijection with the original subset solutions.

For the counting statement one may start directly with counting 3-CNF solutions. Use the usual base-ten Subset Sum encoding: one digit per variable indicates a choice of exactly one truth value; each clause has a digit of target 4 counting true literals. Give each clause two slack weights 1 and 2 in that digit only. A clause with one, two, or three true literals has exactly one slack subset giving total 4; with none it cannot reach 4. No carry occurs. Thus the subset encoding and the signed-sum construction are both parsimonious. Given any endpoint, its correctness is checked by the forward recurrence with polynomial bit complexity; its size is at most the driver sum by the backward triangle inequality. Hence decision membership in NP and counting membership in #P hold as well.

## Literal realization by a given increasing prefix

The drivers 2c_1,...,2c_d can be made the terminal values, from the top down, of an actual absolute-difference triangle on d *positive even gaps*. Set the last entry at each row i to 2c_(i+1). Work upward from the bottom row and from right to left within each row: for a known right value v and prescribed child w, put v+w on the left. Its adjacent absolute difference is w. The resulting top row supplies the preceding block of gaps. Prepend the fixed gap 1 from 2 to 3. Locality means the last d gaps alone supply the d marked drivers after appending the final gap 2x_0. The first tie in the prime-label convention is at fold d+1 (the first fold forms the final gap). Since 2 is invertible mod M, the reference residue for the actual terminal label is just the shifted doubled residue.

This embedding even lets the constructed suffix pass any *fixed wheel coprimality test*: begin the block after a fixed odd anchor coprime to the wheel, scale the even drivers and gaps by the wheel product, and choose a power of 193 when the wheel does not contain 193, or a power of another fixed odd prime outside it. All new labels keep the anchor's unit residue. The construction does not make the labels consecutive primes or bound their gaps by a constant. The earlier fixed prefix can be any true prime prefix whose last prime does not divide the wheel product.

## The exact boundary

Without a residue, the supplied tie is an observation at which all surviving endpoints have already merged; it is not a wall prediction. With a residue, even this restrictive family can hide a subset-sum count. A pseudopolynomial reverse table over heights up to the sum of binary-encoded drivers still works, so this is a succinct input obstruction. It explains why the small finite inverse fibers on actual primes are arithmetically meaningful. It does not say that the fixed-193 protocol, or decoding for genuine consecutive prime prefixes, is NP-hard, and it neither proves nor separates levels of PH.

A direct replay checked 360 deterministic small instances: 469 alternate endpoints in total, with exact agreement with subset counts, no earlier ties, and a positive even-gap embedding in every case.
