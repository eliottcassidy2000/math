
# The two new shifted-row-85 words have exact minimum gap-wheel cutoffs

Combine the [explicit upper wheels for the two new words](https://github.com/eliottcassidy2000/math/commit/9141f788cc9da89cb30b0613094a4a827d49ee32) with the independent lower certificates below.

| Depth | Last impossible prime cutoff | Exact minimum prime cutoff | Lower certificate |
|---:|---:|---:|---:|
| 164 | 263 | **269** | 69 nodes, 67 integer weight leaves |
| 167 | 271 | **277** | 307 nodes, 281 integer weight leaves |

Reflection of half-offsets conjugates every residue choice, so the same minima hold for the reversed words. These are global lower bounds on the prime cutoff, not five-change lower bounds near previously printed wheels. A complete gap wheel forces all gap sites composite for sufficiently large numbers in its progression. Actual simultaneous primality of the marked sites is not proved; under Dickson's conjecture this wheel gives infinitely many realizations.

## Proof certificates without an optimization dependency

A legal phase for p is a half-offset residue avoided by all marked sites. It may cover several gaps, and p can supply at most one phase. At the root absorb every forced single legal phase, which can only help coverage. In each lower certificate first branch on the new cutoff prime, identifying phases with identical coverage of the remaining gaps. There are 51 physical coverage masks for each word at the respective lower cutoff. The empty mask representative also covers the option of not using this prime.

Within a branch, choose one still-uncovered gap. A completion must cover it with at least one further allowed prime-phase pair. The certificate branches on every such pair, removes that prime from the available set and removes all gaps that phase covers. Each terminal node supplies nonnegative integer gap weights. The verifier adds, for each available prime, the heaviest legal phase's weight. If the total is strictly below the remaining gap weight, no completion can cover all those gaps. There is no restriction on rephasing earlier *uncommitted* primes.

A floating-point linear program suggested the weights, but the result does **not** depend on those solver numerics or on a mixed-integer solver's answer. The bundled standard-library verifier confirms branch coverage, recomputes every phase from the literal word, and checks each strict weight inequality with exact integers. The least margins are 5,495 at cutoff 263 and 1,999 at cutoff 271 in the stored weight scales. It also directly verifies the two known upper wheels on every marked and unmarked position and recomputes the height-six apex.

## Replay

The [certificate data](gilbreath_depth164_167_wheel_certificates.b64) are zlib-compressed JSON in base 64 (SHA-256 of the distributed text: a175bb8475150fb0fb85de98c329d30ec4cc34f74a7ac60bf208914e068d73c9). Keep them next to the [verifier](verify_gilbreath_depth164_167_wheel_certificates.py) and run ordinary Python 3.10 or later, without the optimization flag:

    python3 verify_gilbreath_depth164_167_wheel_certificates.py

No external packages, solver, or network access are needed.
