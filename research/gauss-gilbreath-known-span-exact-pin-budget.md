# Keeping the span changes the sharp Gilbreath pin budget

The [signed coefficient fiber](https://github.com/eliottcassidy2000/math/commit/99f299fe1b831176465b743a61edd5ff1fc638ec) priced individual top pins when the free entries could vary independently. The [same-span two-hole prime alias](https://github.com/eliottcassidy2000/math/commit/88348fbd687c547b76cfe71632f4f9e8fd7eb5fc) makes a different invariant natural: prescribe the total of the top **half-gaps**. Here is the exact pin budget on that integer model. It does not impose prime realizability.

Fix n=d+1≥2, a feasible top parity, and a strict signed triangle. Write w·x for the signed apex. In any pair with the same total Σx_i and the same exactly pinned positions, the top difference is an even integer vector supported on free positions F, with sum zero. Thus:
```
Apex mod 2^h is determined in the worst case on this sign chamber
iff all w_i at free positions are congruent modulo 2^(h−1).
```
A singleton free position always qualifies, since the sum fixes it completely. For sufficiency, subtract the common coefficient from the form on the free positions. For necessity, if two free coefficients differ modulo 2^(h−1), start with a positive integer row of the prescribed parity in the chamber. Scale by a sufficiently large odd integer, then add 2 at one free site and subtract 2 at the other. This preserves the span, the exact values at pinned sites, the parity of every cell, and all strict inequalities, while changing the requested apex residue. Thus the lower bound concerns worst-case rows with fixed span shared by the two examples, not every prescribed numerical span.

Consequently the number of exact pins needed for a sign sheet, once its coefficients are known, is n minus the largest residue-class multiplicity of w modulo 2^(h−1). In particular, put q=2^popcount(d) and m=n−q.

- **Modulo four:** exactly min(q,m) pins, independent of the sign sheet. With n a power of two the span alone determines the apex mod four.
- **Modulo eight:** the worst sign sheet requires exactly n−ceil(max(q,m)/2) pins. For the upper bound, split the q odd positions into the two odd residues and the m even positions into the two even residues. Some residue class has at least ceil(max(q,m)/2) sites. The bound is sharp: split these two groups as evenly as possible subject to the zero coefficient sum. If a is the number of 3s and b the number of 2s, the only constraint is a+b≡q/2 mod 2, by the signed coefficient fiber. Take a=q/2 and an even b closest to m/2 when m is odd, or when m=0. If m>0 is even and m/2 is even, use both exact halves. If m/2 is odd, shift the half-count in the smaller group by one. This never exceeds the larger group's half-count. The only potentially problematic equality q=m with m/2 odd would force q=m=2 (since q is a power of two), which is impossible: n=4 gives q=4. The constructed residue allocation therefore occurs on a strict sign sheet.

For a specific allowed shift 2(e_j−e_l), its effect is exactly 2(w_j−w_l). Under uniform free signs and n≥3, the residual choice between the two permitted mod-eight differences is fair; the even-sum mod-four coefficient fiber has a free binary coordinate on that pair (flip a coefficient there and one outside the pair). This is not a claim that actual prime inequalities distribute freely.

At width 8 the contrast is especially simple: without span, mod-four apex needs all eight individual pins; with span it needs none. For mod eight, four pins suffice in the worst case with span. This separates the information supplied by an endpoint-to-endpoint length from the information supplied by integer height marks.
