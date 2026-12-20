# One adaptive parity bit repairs a silent whole-test error

Use the [exact online one-erasure certificate](./euler-row172-sharp-online-one-whole-prime-erasure.md) and the [fixed colouring reduction](./gilbreath-row172-silent-whole-test-error-threshold-colouring.md). Let b be the true rejection vector of a candidate tape, let y be the reported vector on the original whole-prime bank, and compare only against the reference output, namely exact row 172. Every bad candidate has weight(b) at least two. The actual prime tape has b=0.

**Sharp adaptive budget: one additional independent parity reading**, assuming at most one total lie across the original reports and the additional read, and allowing the chosen parity to depend on the original reported vector.

- If y=0, the row is certified already: no vector of weight at least two is within one error of y. Ask nothing.
- If y has weight at least two, the actual tape is incompatible with the one-error promise, so do not certify its row. Ask nothing.
- If y=e_p has exactly one reported failure, independently read the parity of **all original tests except p**. Any bad candidate consistent with y is exactly b=e_p+e_q for some q≠p. It has already spent its one lie in the original reports, so the new read is correct and equals one. The actual b=0 has spent its lie at p, so its new read is correct and equals zero. Thus certify if and only if the supplemental bit is zero.

The known two-prime false tape shows why no additional read cannot work. In particular no colouring of the full conflict graph needs to be computed for this adaptive classification. For **two announced erasures** and no lies, if both erased positions are present and every known bit is zero, read either erased position independently: a bad compatible vector must fail both. The same witness makes one such adaptive read necessary in the worst case.

The parity is an independent report, not an XOR of the possibly wrong reports. The result decides whether the reference row is certified for all tapes in the transcript; it does not reconstruct every arbitrary candidate row on rejection. The proof applies uniformly at stopping prefixes because its input is the no-lookahead distance-two statement.
