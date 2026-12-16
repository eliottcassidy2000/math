# Common-residue Gilbreath words have an exact endpoint dichotomy

Extend the [one-ended obstruction for the four cap-ten extremizers](https://github.com/eliottcassidy2000/math/blob/c3cab673a1e6efe38d6b2e4e558d7d7a9dd07612/research/ramanujan-gilbreath-extremal-run-nearest-neighbor-gaps.md) to **every** finite all-prime-admissible word with common absolute half-gap-difference residue c=1 or 2. With the maximum permitted gap removed, each endpoint is either completely dead or permits indefinitely many admissible extensions; there are no endpoints that admit just finitely many further vertices. The criterion uses only the last two point residues mod 3 and, in one case, a finite scan of strictly smaller half-gaps.

## Rule and proof

Orient the word toward the endpoint to be extended (reflect it for a left endpoint). Because there are at least three vertices and c is nonzero, its prime-point residues cannot all be equal modulo 3. An admissible translation therefore has a *unique* point phase modulo 3, with both point residues in {1,2}. Let (a,b) be the last two point residues in that phase, and e the last positive half-gap.

If a new half-gap d is larger than e, the required relation is d−e≡c mod 3. Its next point residue must be b+2(e+c)≡2b−a+2c. The only forbidden state in this test is (a,b)=(c,c). On the other three states the upward map cycles:
```
c=1: (1,2) → (2,2) → (2,1) → (1,2).
c=2: the same cycle with 1 and 2 exchanged.
```
Whenever the mod-three test passes, choose d>e in that residue class and set d≡0 mod every prime other than 3 up to the new word length (include parity by taking an even ordinary gap). For each of those primes the new point then repeats the old endpoint residue and does not fill a missing class. Primes larger than the number of sites cannot be filled. CRT supplies arbitrarily large such d. Iterate the three-state cycle. The nested sets of possible initial residues mod any fixed prime are all nonempty, so even the resulting infinite offset sequence omits a class at every prime. This does not imply that a translate consists of primes.

At the forbidden state (c,c), the only possibility is a strict decrease 1≤d<e with d≡e−c mod3. Test these finitely many d by the standard extension condition: the new point must not occupy the unique missing offset class at any prime up to the new word length. If none pass the endpoint is dead. If one passes, the new point has residue 2c (mod 3), so the new state is (c,2c), on the upward cycle. Thus **one successful smaller step is enough** to unlock indefinite extension. For c=0 the three-state distinction is unnecessary: a sufficiently large next gap can repeat the endpoint at every small prime including 3 and preserve residue zero.

## Examples from the capped-residue ceilings

For the particular extremizing witnesses printed in [the cap/residue replay](https://github.com/eliottcassidy2000/math/blob/8410b18329c2dcfe0dca541697309a1ae4a9b34d/research/gilbreath-cap-eight-through-fourteen-common-residue-prime-ceilings.md), the least same-residue admissible **ordinary** outside gaps are:

| cap | c | vertices in witness | left | right |
|---:|---:|---:|---:|---:|
| 8 | 1 | 13 | 12 | 10 |
| 8 | 2 | 6 | 18 | 18 |
| 10 | 1 | 32 | 18 | dead |
| 10 | 2 | 7 | dead | 14 |
| 12 | 1 | 33 | dead | 14 |
| 12 | 2 | 7 | dead | 14 |
| 14 | 1 | 60 | 18 | 18 |
| 14 | 2 | 22 | dead | 16 |

These rows describe the named witnesses, not an enumeration of every extremizer. At a live end, the criterion proves that an arbitrarily long finite continuation with an unbounded gap cap is always possible at the **admissibility** level. On actual primes, a dead end is an unconditional obstruction when the values exceed the tested wheel primes; a live end does not prove prime occurrence. Even a real prime block does not force the next prime into the indicated class. That's the distinction between a finite certificate for a capped run and a uniform bound for the unrestricted difference branch.

Archive moves: [named common residues](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/named-rail-lists-and-common-residue-guards.md) retain the previous gap, the [Ferrers CRT cut](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/ferrers-residue-crt-splits-matched-cuts.md) separates one named endpoint from the wheel phases, and [acyclic fold chambers](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/acyclic-fold-chambers-triangle-and-long-cycle-gluing.md) suggest treating the decreasing exception before entering a monotone phase. This does not settle Gilbreath or a Cramér-scale gap bound.
