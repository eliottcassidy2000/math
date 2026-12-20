# A smaller composite fence for the span-200 score-six tape

The [shortest-tape search](https://github.com/eliottcassidy2000/math/blob/7fa172d8327c9bf0a810c100544b773333ba45a5/research/shannon-gilbreath-score-six-shortest-tapes-and-prime-adjacency.md) gives the eleven protected offsets 0,14,32,56,84,114,144,146,176,182,200. A new composite fence reduces its progression modulus by **5767=73·79**. It uses all primes through 71, but changes several of the selected residue classes; 73 and 79 were both individually necessary for the previous exact choice of classes.

Here is the new progression for the starting integer n:
```
n ≡ 300814088797043578232116097 (mod 557940830126698960967415390).
```
The selected residues of n at their primes, in order, are
```
2:1 3:2 5:2 7:2 11:6 13:2 17:14 19:2 23:21 29:25 31:21 37:31 41:31 43:13 47:28 53:27 59:15 61:19 67:48 71:52
```
For every offset 0≤t≤200, some selected prime divides n+t **if and only if** t is not on the protected list. This is a finite certificate, checked by testing every integer offset against the displayed residues. The modulus is the product of the twenty primes. For n>71 all the guarded entries are therefore composite. The protected linear forms on the progression remain admissible: at primes dividing the modulus they are all nonzero, and each other prime exceeds 71 and sees only eleven forms. Dickson's conjecture would give consecutive copies; the fence by itself proves no such copy exists.

The search was a weighted set cover with a partition constraint. The universe is the set of unprotected offsets; each available prime and starting residue covers one progression, with all protected points removed from its eligibility test. At most one residue can be taken per prime. Repeated randomized greedy passes used logarithmic prime cost, then the final answer was checked deterministically. This is a smaller explicit fence, not a certificate of minimal modulus. Keeping the mutually exclusive residue choices attached to each prime is the [common-register gluing](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) step.