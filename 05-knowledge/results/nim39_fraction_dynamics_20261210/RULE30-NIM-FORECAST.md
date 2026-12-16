# Before pulling after eb765af050

**OPEN predictions, recorded before inspecting new main.** The anchor is the single-seed [collision triangle](RULE30-NIM-TABLE.md). The nuisance is that a Lucas or digit-parity sequence can have constant triangular rank. The niche is the joint rank of two temporal observers, with the missing visible right bit retained. The wildcard is the [four-read sign](RULE30-NIM-HESSIAN.md) on a moving dyadic shell.

1. Exact consecutive leading minors will fail early. A surplus of O(log width) dates should restore full rank simultaneously across windows, and the null words should have no fixed small Nim weight.
2. A uniformly bounded rank inside every legal rectangle should force repeated dyadic prefixes at bounded exponent gaps. I predict that the missing coordinate is the address of the highest earlier bit, so the converse for a single column fails even for sequences with very small four-read bias.
3. I predict that the visible right bit paired with the center does force unbounded rank by a left-edge argument. The strongest obstruction should compare two times separated by the length of a whole observation block. Test whether removing the right bit loses a pivot on every scale.
4. I expect a triangular coding statement. Inside a dyadic shell the XOR difference between two high digits is carried by the two entire initial spatial rows at those ages. A small rank measured only at the origin may coexist with maximal spatial rank on a narrow sloping window.
5. The raw four-read statistic ought to be controlled by the single-bit derivatives on a randomly translated shell. I expect a counterexample if one removes translations, and a positive result if one retains one nested level of derivatives.
6. Rather than estimating a signed mean at every width separately, I predict that a one-sided density of scales with a local loss of synchrony suffices to exclude every fixed period. Look for a test involving only two power-of-two lags with a common odd clock residue.
7. In the nonlinear recurrence I predict that rank is created by collisions at the last possible meeting of fronts. Distinguish that path from the collection of lower-degree terms with the same numerical parity. A Boolean monomial witness alone should fail for the physical seed.
8. Wildcard. A center sequence can be made almost indistinguishable from a random word under four-read testing although its entire collision triangle has rank one. Conversely a highly ranked triangle can have a systematic four-read bias. Test whether the two claims can be separated even with sharp rates.

## What changed after the pull

The first pull reached d637b91859. The useful incoming idea was to preserve the overlap in [two signed Collatz tables](../../../research/collatz-two-table-overlap-reflected-parity-transport.md). For Rule 30 a digit flip is easy inside a shell. At a carry the missing coordinate is a short prefix from the next shell. Later work on [signed cut rank](../../../research/rule30-rank-current.md) meets this approach when every earlier high address is retained.

| Prediction | Outcome |
|---|---|
| 1 | **FINITE-EXACT**. The leading 21-square fails. One skipped date repairs it. [The interval census](RULE30-NIM-PIVOTS.md) includes six failures even on the available longer windows. The growing-width estimate is **OPEN**. |
| 2 | **PROVED**. Rank at most $r$ gives equal prefixes among any $2^r+1$ columns on common legal dates, by counting. [Restoring high addresses](RULE30-NIM-SEPARATION.md) gives the full binary cut. Repetition alone misses the carries. |
| 3 | **PROVED** for the [pair with the visible bit](RULE30-NIM-SEAMS.md), in explicit bands. The center alone is **OPEN**. |
| 4 | **PROVED** in a different spatial form. [Three bits of four neighboring collision products](RULE30-NIM-18.md) force rank while preserving only one XOR of the outer pair. Maximal spatial rank is **OPEN**. |
| 5 | **PROVED** reduction to a [signed split at a stopping depth](RULE30-NIM-GATE.md). The last sign remains **OPEN**. |
| 6 | **PROVED**. Even one odd rectangle per pair of clock parameters suffices with [two time origins three apart](RULE30-NIM-CLOCKS.md). The [half-threshold](RULE30-NIM-FIRST.md) is a separate test using only the original time origin. |
| 7 | **PROVED** first discrepancy at $2^i+18$ for $i\ge8$, giving a [rank tradeoff](RULE30-NIM-18.md). Which matrix bears that rank remains **OPEN**. |
| 8 | **PROVED** both separations for [abstract binary words](RULE30-NIM-SEPARATION.md). Neither example asserts single-seed realizability. |
