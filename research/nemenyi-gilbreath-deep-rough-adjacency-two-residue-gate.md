# A joint prime-adjacency gate near the square-root sieve

The [rough-adjacency construction](https://github.com/eliottcassidy2000/math/blob/75607885bf8fb35ca1d6b9b6118df144f1c2c4a5/research/euler-gilbreath-rough-adjacency-in-every-carry-chamber.md) retains arbitrary marked difference shapes even when every intervening integer is certified composite. It uses a sieve far below the square-root cutoff. The next lemma is a different, deep-sieve constraint: several intervening survivors cannot independently choose to be composite. It uses their shared location on the multiplication board.

## Joint residue gate

Let Q be an odd integer, Q≥5, and 1≤H with H²<Q. Consider an interval I of length L≤Q inside (Q²,Q²+2QH]. Call an integer Q-rough if it has no prime divisor at most Q. Let R₁ and R₃ be the counts of Q-rough integers in I in the two odd classes mod 4. Then

    # actual primes in I ≥ R₁+R₃ − min(max(R₁,R₃), 1+floor(sqrt(L)/2)).

In particular, if an open interval between two marked primes lies in this band and contains two Q-rough survivors of opposite residues mod 4, the marked primes are not consecutive. This test does not need to establish either survivor's primality individually.

## Proof

Since Q²+2QH<Q³, a Q-rough composite there has exactly two prime factors, with multiplicity. Write these as Q+r and Q+s with positive even integers r,s. The product has the form

    Q² + Q(r+s) + rs,     r+s≤2H,     rs≤H².

Distinct admissible factor sums r+s differ by at least two. Their bands are separated by at least 2Q−H²>Q; hence at most one band can meet I. This means every rough composite in I has the same factor midpoint A and is of the form A²−b². The radius b is nonnegative and has the opposite parity to A, because the two factors are odd. Thus all the rough composites have the same residue mod 4. Moreover, any two radii in I have b_max²−b_min²≤L and therefore b_max−b_min≤sqrt(L). Only one parity of radii is available, giving the other bound on the number of composites. Every prime in I exceeds Q and is Q-rough, proving the displayed inequality.

## Exact check and scope

At Q=101 and H=5, the odd primes 10601 and 10613 have two intervening survivors of the sieve through 101: 10607 and 10609. They are 3 and 1 mod 4. The gate proves the endpoints are not consecutive; independent trial division identifies 10607 as prime and 10609=103². The proof uses a joint residue obstruction, not a claim that every individual screened candidate is prime.

Here the absolute range condition is essential: the scale H<sqrt(Q) is a fourth-root scale relative to Q², while the sieve cutoff Q itself is close to the square root of the height. It is therefore separate from the Ferrers chamber scale and cannot be imported into the polynomial-cutoff six-flank sieve. The [Cramér analogue and deterministic inverse theorem](https://arxiv.org/abs/2607.08712) remain a guide for which shapes to exclude, not a justification for treating actual consecutive gaps as independent. This gate rules out some adjacency claims but does not supply the required uniform prime-2 wall estimate for Gilbreath.
