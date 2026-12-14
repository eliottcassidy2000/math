# Interacting normalized gap fours: exact finite splice cutoffs

**Wheel model and finite actual-prime audit.** Here the normalized raw cap is 4; entries equal to 4 are called hot and entries 0 through 3 are cool. [Euler's one-hot interior bound](https://github.com/eliottcassidy2000/abstract-structures/commit/bdabee20ce16eaa5958c16f902227ddccd47ce99) is depth 18 mod 105. Two interacting hot entries raise the sharp mod-105 cutoff to **31**, not twice 18. For completely admissible offset words (all odd primes checked, not merely the finite wheel), the cutoff is **24**. In the mod-105 worst case the two hot entries are at distance **2**, with a raw zero between them. No claim is made about unconditional consecutive-prime realization of the last admissible words.

| Number of hot entries allowed | mod 105 | mod 1155 | all prime moduli |
|---:|---:|---:|---:|
| at most 1 | 18 | 18 | 18 |
| at most 2 | 31 | 24 | 24 |
| at most 3 | 40 | 30 | 27 |
| at most 4 | 41 | not tested here | not tested here |
| at most 5 | 51 | not tested here | not tested here |

Each table entry is the first universally binary depth in its stated model, with a legal witness one depth before. With two and wheel 105, there are four survivors at depth 30, all with separation two, for example 2220221232101040422202101232102. With all moduli checked, the two survivors at depth 23 are 012321040401220221232102 and its reverse. In the three-hot fully admissible model, four witnesses survive at depth 26. The corresponding prime sharpness would follow from Dickson by adding the usual CRT guards on unwanted sites; our unconditional assertions are the wheel upper bound and the explicitly sieved finite actual-prime cases below.

## A sharp sparse-splice rule with no bound on the number of hot entries

Spacing means distance in raw gap indices, not the number of intervening cool entries. The following are sharp depths modulo 105 if **all** neighboring hot entries are at least the stated distance apart:
```
minimum spacing   9  8  7  6  5  4  3
first binary     19 26 27 27 33 33 33
```
Thus without a bound on their total number, hot fours separated by at least two cool entries all cool by depth **33**. Equivalently this forbids both allowed distance-two patterns 404 and 434: mod 3 already excludes adjacent fours and the other two possible middle symbols in a distance-two pair. A weaker motif condition is still sufficient: forbidding **404 alone** gives a sharp bound of **35**, while allowing 434. The last witnesses in this weaker class have 434 but no 404. These cutoff proofs do not depend on a finite hot-entry budget: the replay's budget exceeds the number of positions at each stated cutoff.

The one-sided hot proof and the two-ended proof are analytically distinct. The [sparse-pulse automaton](https://github.com/eliottcassidy2000/math/commit/135ad5c595093bb78acb4aaa20d4ad79fa31fdbe) keeps one driver trace; here the allowed bad parent may switch sides. The exact certificate grows a cone by adjoining a symbol at either endpoint. A bad child must have a bad parent since two binary parents give a binary child. At depth four all all-cool parents are binary by the mod-15 cap-three lemma, so initialize exactly the legal bad length-five words and omit the all-cool ones. Hot budgets, spacing, and forbidden contiguous motifs are hereditary under deleting either endpoint. Extending every retained parent and checking the literal child apex and wheel admissibility therefore enumerates all bad words at the next depth. Empty means permanent extinction within that hereditary class. For the full-admissibility table one only needs primes at most the number of offset points: above that, the finite set cannot cover all residues.

The interaction is not monotone in separation: two hot fours at distance 7 can last through depth 26, and distance 8 through depth 25, but distance 9 lasts only through depth 16 in the exact two-hot sieve. The lone-gap transport cannot be combined by adding two independent maximal lifetimes or sorting by Euclidean distance. The hereditary motif test preserves the needed comparison geometry.

## Actual-prime audit through twenty million

Restrict to cones with exactly k hot fours and all other normalized gaps at most three. The latest bad apices in the finite run occur at depth 11 for k=1 (start 1225061), depth 9 for k=2 (start 422057), and depth 10 for k=3 (start 21557). For example the k=2 witness is raw 2232104040, with apex 2. These are finite measurements, and “exactly k” is not monotone when k changes. The larger wheel bounds above do not say that an unknown full prime cone has the requisite cap or hot spacing. [Runnable replay](https://github.com/eliottcassidy2000/math/commit/fc93b7f7ff1f8592c85597da6e0d27e46cf2a88b).

## Both short interaction motifs are necessary for persistent heat

The same exact recursion also works when only **434** is forbidden and 404 is allowed. The sharp cutoff for that class in wheel 105 is **76**, with 320 last words at depth 75. Together with cutoff 35 when only 404 is forbidden, this yields a two-mark criterion: every bad apex at depth ≥76 has a bad depth-76 ancestor that contains **both** 404 and 434. These are physical consecutive-gap motifs (10,2,10) and (10,8,10), and both occur within a single 77-gap ancestral patch, not just somewhere far apart in the entire cone. For a containment-only upper test it suffices to exclude even one of them; their effects are not interchangeable (35 versus 76). The wider cap-four positive wheel can sustain nonbinary behavior, so the absence-of-one assumption cannot just be omitted. The finite check is `run(105,4,80,85,1,["434"])`, reaching an empty layer exactly at depth 76. This criterion does not assert where either motif occurs in actual prime-3 cones.
