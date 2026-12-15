# Two-copy Frobenius height information: the exact sparse-descent census

[Source crosswalk and proof](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c657f25b1a5c6a6049b4d62a0b78b30f15299c85/notes/project11-two-spaced-frobenius-copies-sharp-classification.md). For coefficient subspace V of base rank r≥3, two Frobenius rows separated by a stride with fixed field E succeed exactly when a unique scalar E-line meets V in a hyperplane. The output has just one base direction. Full rank r still requires r independent directions, so this adaptive compression is suitable only when the one retained read suffices. The proof's same-mark obstruction is that two successful strides require gcd(g1,g2)≥r−2 (or ≥r−1 if they retain the same direction), where gi is fixed-field degree.

Direct count over F_64, using polynomial x^6+x+1. Enumerated the subspaces by adjoining a new outside vector, taking V union (V+x), and deduplicating. On each subspace independently tested x ↦ x^(2^a)−cx for all 64 scalar choices c: it gives a nonzero prime-field output after rescaling iff an image has exactly two elements. Compared with the heavy-line criterion at every subspace/stride, for 4092 decisions.

| rank r | stride a | fixed-field degree | subspaces tested | successes |
|---|---:|---:|---:|---:|
|3|2|2|1395|315|
|3|3|3|1395|882|
|4|2|2|651|0|
|4|3|3|651|63|

Mixed success is not automatic. At rank four, any coprime pair of fixed-field degrees is barred by the same-coefficient hyperplane intersection even if each stride has model witnesses on its own. The obstruction is local at one p, not an across-primes height bound.
