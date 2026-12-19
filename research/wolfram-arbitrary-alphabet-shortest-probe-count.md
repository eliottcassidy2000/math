# Count every shortest noisy one-update rule probe, at any radius

Combine the [arbitrary-width de Bruijn probe](https://github.com/eliottcassidy2000/math/blob/d363fc0717ad7d6661351edf1d22aedc6374d1b4/research/wolfram-shortest-noisy-one-update-rule-probes.md) with [Cauchy's elementary minimizer count](https://github.com/eliottcassidy2000/math/blob/0314bcd3fe5e262e521a40d9ca7a7e9872e36786/research/cauchy-wolfram-one-update-fault-tolerant-seed.md). Let the alphabet have q≥2 symbols with marked vacuum 0, and let the centered neighborhood have length m+1 (m=2r). With d required occurrences of each neighborhood (e.g. d=2t+e+1), the shortest occupied span is (q^(m+1)−1)d−m. Set N=q^m. The exact number of shortest seeds up to translation is
```
1/N · multinomial((q−1)d; d,...,d) · multinomial(qd; d,...,d)^(N−1).
```
The first multinomial has q−1 entries and the second q entries. For binary rules this simplifies to binom(2d,d)^(2^m−1)/2^m. At radius two the clean count is 2,048, and one erased report gives 29,386,561,536 seeds (d=2).

## Why the count simplifies

Consider the de Bruijn digraph on m-symbol vertices with its vacuum loop removed and d copies of every other edge. At the span lower bound the input reads precisely one Euler circuit rooted at the all-zero vertex. Its first and last edges compel the seed to start and end in a nonzero symbol; arbitrary positions for d vacuum reports outside the expanded span do not count as different seeds.

In the full de Bruijn digraph the adjacency matrix A satisfies A^m=J for m≥1: after m shifts, the string of newly appended symbols is exactly the destination state, uniquely. Thus on the sum-zero subspace A is nilpotent, and qI−A has nonzero eigenvalues all q. The directed matrix-tree theorem gives q^(N−1)/N rooted trees (the cofactors are equal by balance). Erasing the vacuum loop changes neither the Laplacian nor any tree. Multiplicity d gives d^(N−1) times this number.

The last-exit enumeration orders ((q−1)d)! labeled outgoing edges at the root, and (qd−1)! remaining edges at each other vertex once its last-exit tree edge is chosen. Divide by (d!)^(qN−1) to forget parallel-edge labels; the qd factors cancel and yield the formula. At m=0 the one state gives the same formula directly by permuting the nonzero symbols. This counts experimental truth-table probes for mathematical local rules, not observations of a cryptographic construction or the dynamics of the Rule 30 prize orbit.
