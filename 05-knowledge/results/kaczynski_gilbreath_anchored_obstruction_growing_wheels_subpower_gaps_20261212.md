# Anchored Gilbreath failures survive every eventually imposed wheel and any diverging gap cap

2026-12-12. A different obstruction from [Euler's unanchored admissible short-gap words](https://app.slack.com/archives/C0CR5PHT4LR/p1797062394705359). It keeps a prescribed finite true-prime prefix, but the full continuation is a sequence of candidates, not primes. It shows why eventual per-prime wheel avoidance together with a gap bound cannot by itself establish the anchored conjecture.

**Theorem.** Fix any finite prefix of the true primes containing 2 and 3. Let B(n)>=1 be any nondecreasing unbounded function. There exists one increasing integer sequence extending the prefix such that

1. beyond the initial 2 all entries are odd;
2. for every fixed prime ℓ, eventually no entry is divisible by ℓ;
3. eventually each positive normalized odd-to-odd gap at index n is at most B(n);
4. the normalized-gap difference array has infinitely many left apices above 1, and these apices may be made arbitrarily large.

Thus even an arbitrarily slow diverging cap can coexist with infinitely many anchored failures, if the rate at which the arithmetic wheel grows is allowed to be arbitrarily slow. The theorem does not assert full prime-tuple admissibility of arbitrary translated long blocks, a prescribed rate of sieve growth, prime-like densities, or primality.

## Exact reset lemma for a constant continuation

Take any finite normalized-gap prefix x of length m with maximum A, and append L copies of some a>=1. In the right edge of the resulting array, the top reading is a, readings at depths 1,...,L−1 are all zero, and the remaining m readings are each at most max(A,a). Indeed the former cones see only a constant row, while all differences stay in the initial interval. Therefore the sum of the right-edge readings is at most

    a+m max(A,a),

independently of L. For an incoming next gap b above this bound, the right-edge circuit x↦|x−y_t| never reflects and gives the final apex b−sum_t y_t. Thus fixing b larger than the bound plus any requested margin forces a large apex at an arbitrarily late position by choosing L. This argument uses the full marked right edge; it does not assume a binary suffix or any density of earlier apices.

## Growing the wheel without losing the prefix

Use successive odd primorials Q_j, increasing to include all odd primes. At each stage make a single positive normalized bridge to a point congruent to 1 modulo Q_j. A bridge of size in [1,Q_j] always exists since multiplying a normalized gap by 2 is invertible mod Q_j. Before admitting a new wheel, wait within the preceding wheel by using one constant normalized gap divisible by the old primorial until the index is so large that B allows the bridge and a new constant a=Q_j. For the first stage any finite setup is permitted.

Now with the finite prefix through this bridge **fixed**, compute its length m and maximum A. Choose b divisible by Q_j and greater than a+m max(A,a)+j+1. Append sufficiently many copies of a so that B allows this b at the final new index, then append b. All positions during the stage remain 1 modulo Q_j, except for the incoming bridge's starting point, which was already legal in the previous wheel. The new apex is >j+1 by the reset lemma. All added gaps respect B from this stage onward because a and the bridge were activated only when allowed, and the reserved b was delayed until allowed. Iterate. Every fixed odd prime eventually belongs to every active wheel; the parity prime was already handled. This gives a single infinite sequence, not incompatible finite examples.

For reference, the raw difference array starts at its first difference row with leading 1 and twice the normalized gaps as its tail. If its raw leading values were eventually all 1, all later normalized left apices would necessarily be at most 1 by |1−2u|. Thus the construction disproves even eventual leading 1 for this candidate model. The construction cannot be substituted for true consecutive primes.
