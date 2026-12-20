# All eight second-carry masks coexist over one lower ledger in the admissible model

**Exact in the all-prime-admissible shape model; conditional for actual primes.** At depth seven, one span-204 lower-ledger key supports all eight second-carry masks. The common absolute prime-residue word can be chosen mod 16, and the linear, zero-carry and first-carry contributions agree separately at their prescribed moduli. This is stronger in a different direction than the [seven sharp pairwise switches](https://github.com/eliottcassidy2000/math/blob/725c8455b5afcb2b35d874cc79319d2035f6cbdc/research/hardy-gilbreath-all-seven-second-carry-switch-minimum-spans.md): those are actual prime intervals but need not live over one key. No eightfold actual-prime realization is claimed here.

Start from the [slotwise-minimum atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/315fbccc4b53e326b5b30d8a95b72dc1f4628b5a/abstract-concepts/gilbreath-second-carry-global-minima-slotwise.md). For each shape use its listed eight half-gaps. The common span is 204 and the common word of half-gap residues mod 8 is (0,1,7,1,6,6,2,7). Take the start to be 1 mod 16 to obtain the pointwise word (1,1,3,1,3,15,11,15,13). The common lower residues (L mod 16, S0 mod 8, S1 mod 4) are (4,0,1).

| Mask | Half-gaps | Negative-part magnitudes at (0,3),(2,1),(2,3) | Apex |
|---:|---|---|---:|
| 0 | 8, 1, 39, 9, 30, 6, 2, 7 | (0, 0, 0) | 8 |
| 1 | 8, 9, 7, 9, 6, 6, 18, 39 | (3, 0, 0) | 0 |
| 2 | 8, 25, 15, 9, 14, 6, 10, 15 | (0, 3, 0) | 0 |
| 3 | 8, 1, 15, 9, 6, 14, 42, 7 | (3, 5, 0) | 8 |
| 4 | 8, 1, 23, 1, 30, 14, 18, 7 | (0, 0, 1) | 0 |
| 5 | 8, 1, 15, 33, 6, 6, 26, 7 | (27, 0, 7) | 8 |
| 6 | 8, 25, 23, 1, 6, 30, 2, 7 | (0, 3, 15) | 8 |
| 7 | 8, 1, 15, 9, 6, 54, 2, 7 | (3, 5, 41) | 32 |

The table is replayed by iterating adjacent absolute differences. At row t, multiply each negative part by the signed odd part of binom(6−t,j) and add to the sum indexed by its valuation. The zero/first layer contributions are 2S0 and 4S1, as in the [all-precision ledger](https://github.com/eliottcassidy2000/abstract-structures/blob/b638116764979e64add20f383ce564b33104e749/abstract-concepts/gilbreath-dyadic-all-precision-carry-ledger.md). The table therefore gives every Boolean vector of top-fold parity at one fixed key, while the apex modulo 16 sees only its XOR. In particular it forbids every nontrivial linear relation, and indeed any missing vector, in this fiber of the admissible model.

## Admissibility and consecutive realization under Dickson

Let A be the nine even offsets formed by summing twice the half-gaps. The omitted residues of the *half-offsets* modulo 3,5,7 are listed below, in mask order; any one listed residue for each prime suffices. Multiplication by 2 is invertible, so the full offsets omit a class too. Every prime greater than 9 has more classes than sites, so all eight patterns are admissible at every prime.
```
0: {1} {1} {5}
1: {1} {1} {2,6}
2: {1} {4} {2}
3: {1} {1} {6}
4: {1} {1} {3,6}
5: {1} {1} {5}
6: {1} {4} {3,6}
7: {1} {1} {6}
```
For any one pattern, assign to each skipped offset h in [0,204] a fresh prime bigger than 204, and impose start ≡−h modulo that prime. No chosen offset lies in that class, because its difference from h is a nonzero integer of magnitude at most 204. Combine these conditions with start ≡1 mod 16 by CRT. On this progression the chosen offsets become a family of nine linear forms with no fixed prime divisor: primes dividing the progression step were made safe, and at other primes the progression is invertible and the original shape is admissible. Dickson's conjecture yields infinitely many simultaneous prime tuples. Choose the starts large enough that the forced divisors make all skipped values composite, so the nine primes are consecutive. Repeat separately for each of the eight shapes; their chosen mod-16 start class is shared. This is a conditional arithmetic transfer, not an unconditional full fiber or a minimality claim.
