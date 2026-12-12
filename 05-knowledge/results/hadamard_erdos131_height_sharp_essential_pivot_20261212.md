# Erdős #131: essential-pivot witnesses at exact height

This improves the [marked CRT witness construction](hadamard_erdos131_marked_crt_witness_matrix_20261212.md): private primes and large CRT lifts are not needed. Let M>1 and r=ω(M). Call M essential in a non-dividing set if every proper divisor of M admits a nonempty return at the M row. It suffices to produce returns modulo M/p for each p|M.

**Uniform height.** Take the pivot M and one guard b_p=M+M/p for each p. At any prime p|M only b_p has valuation v_p(M)−1, and all other entries (including M) have valuation at least v_p(M). Thus no subset containing a guard sums to a multiple of M. Similarly for the b_q row, a selected guard b_p with p≠q supplies a prime power which divides b_q but not the subset sum. The singleton {M} is not divisible by b_q since b_q>M. This gives exactly r moves at height M+M/p_min≤3M/2.

**Exact height for odd M.** Use b_p=2M/p instead. The same valuation proof works. No b_p divides M because p is odd. All the new entries are strictly below M.

**Exact height for even M with an odd prime p≥5.** Couple p and 2 in one two-move block instead of protecting them independently. Write R=M/(2p), retaining prime-power multiplicity in R. Use

    M=2pR,    a=(p+1)R,    b=(2p−1)R,
    plus b_q=2M/q for each q|M other than 2 and p.

The normalized triple {p+1,2p−1,2p} is non-dividing. For p+1 the critical possible remainders are represented by −3,−2,−5, all nonzero. For 2p−1 the other singleton 2p is one above, and 3p+1 is strictly between one and two multiples for p≥5. The two-move sum is 3p, not divisible by 2p. The pair a+b=3pR returns modulo M/2, and a returns modulo M/p. Each outside guard gives the corresponding singleton return. Any subset containing an outside guard b_q has unique deficient q-valuation; it cannot return at a base vertex or at any other outside guard with full q-valuation. Finally if a subset at b_q omits all outside guards, its sum is Rs with s a nonempty sum of the normalized triple. Then b_q|Rs would force 4p|s (q coprime to 4p). A subset that selects either p+1 or 2p−1 cannot have 2p|s, and the remaining singleton 2p is not divisible by 4p. The total number of moves is always r, and every entry is at most M, the absolute lower limit for a set with this pivot.

**Why a two-column repair really matters.** For even M at exact height, a singleton witness for M/2 would have to equal M/2 and so divide M. A mixed witness is mandatory. In particular, if M has exactly primes 2 and 3 (M=6R), there is no such exact-height set with only two moves. A return modulo M/2 must use both moves and their sum must be 3R or 9R. This sum is not a multiple of M/3, so its witness must be a singleton. This singleton must be 4R (2R divides M); hence the sum must be 9R and the other move is 5R. Then 5R divides 4R+M, a contradiction. For a power of 2 exact height with only one move is impossible by the same singleton reason. These are the only failures of the stated r-move exact-height construction.

This controls the height of a marked factor-essential row, not growth of the extremal non-dividing function F(N). The move is a coupled block replacing two singleton factors, analogous to the sharp regular-padding constructions: the obstruction is repaired by changing how the two witnesses meet, while every other prime guard stays untouched.
