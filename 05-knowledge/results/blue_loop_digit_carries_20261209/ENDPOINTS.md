# Endpoint buckets: two clocks, three cuts, one carry

## Parity decodes the terminal lift

Every signed lift uses \(1,\ldots,k-1\) exactly once as absolute steps, hence its terminal clock address \(z\) always has parity \(h_k=\binom{k}{2}\bmod2\). This simplifies the carry computation in [the main proof](README.md). For odd \(k\), \(z\) is the unique lift of \(r=r_{k-1}\pmod k\) having that parity. For even \(k\), every terrace endpoint already has the required parity and changing the midpoint sign exchanges its two lifts. Thus the closing half is selected as follows:

- Odd clock: **all** lifts close for \(r\equiv h_k\pmod2\); **none** close otherwise.
- Even clock: exactly **half** of the lifts of each terrace close.

The running signed word needs all the bits, but the terminal cycle needs only a parity comparison. This is stronger than matching a decimal suffix, and doesn't conflate the cyclic address with the size of the tournament.

## The diameter reading is intrinsic

On the transport clock, the already established degree jump at 0 and \(k\) places the high-degree vertices at addresses \(0,\ldots,k-1\). The diameter arcs \(x\to x+k\) hold on the semicircle beginning at \(z\). Consequently the number \(s\) of high-degree vertices beating their mirrored vertex is \(k-r\) in a closing presentation (where \(z=r\)), and \(r\) otherwise. On the folded clock, this binary color is one interval against its complement, both nonempty. It has no nonidentity translational symmetry. The value of \(s\) is an isomorphism invariant of the unmarked tournament: involutory anti-reflections are conjugate by an automorphism. In particular two different \(s\)'s separate isomorphism classes, not merely presentations.

Use this to strengthen the fixed-terrace injection. Let \(\pi\) be the quotient cycle of the transport from a fixed terrace. If two of its lifts gave opposite ends of one physical line, compare the second transport with the inverse of the first, which is also a transport for the opposite end. Their ratio is an automorphism whose quotient action is \(\pi^2\). It would preserve the diameter color, impossible for \(k\ge3\). Together with the binary-kernel argument this proves that **all** \(2^{\lfloor k/2\rfloor}\) lifts of a fixed terrace give distinct physical lines when \(k\ge3\). It does not rule out collisions across different terraces.

The centralizing automorphism subgroup is an odd-order subgroup of \(S_s\times S_{k-s}\). The [Dixon bound](https://doi.org/10.4153/CMB-1967-048-9) therefore improves every transport-fiber bound to \(3^{(k-2)/2}\) (with its integer part understood), since both color classes are nonempty.

## Why there is a genuine factor 3

Write \(T(k;r)\) for the normalized terraces with terminal residue \(r\). Close the terrace to a cyclic word by adding the terminal-to-zero comparison of unoriented length \(d=\min(r,k-r)\). The word has exactly **three** edges of length \(d\), except when \(d=k/2\), where there are two. Cut at the next such edge in cyclic order and subtract the new starting address. This is a deterministic map of the endpoint bins indexed by \(\{\pm r\}\). All corresponding cuts are legal terraces.

In the three-cut case it acts freely for \(k\ge4\): equality of normalized cuts would give a nontrivial cyclic position shift changing the word by a uniform translation, preserving the three marked edge positions and therefore cyclically permuting them. The shift has order 3, so **every** edge-length multiplicity would be divisible by 3. A different length occurs once or twice, contradiction. Pointwise negation of addresses commutes with this cut map, exchanges \(r\) and \(-r\), and acts freely for \(k>2\). Together the operations partition the pair of endpoint bins into six-element sets containing three of each signed endpoint. Thus:
\[
 T(k;r)\equiv0\pmod3\quad (k\ge4,\quad 2r\not\equiv0\bmod k).
\]
In the midpoint case, equality after changing cuts would require a translation of order 2 on the addresses, necessarily by \(k/2\); it would exchange the two endpoints of the same edge, not move to the other occurrence of that length. Thus the midpoint cuts also pair without fixed points at \(k\ge4\). Independently, multiplication by units gives a bijection of terminal bins with the same \(\gcd(r,k)\); when \(k\) is prime all nonzero bins have equal count. These are genuine digit symmetries, not factorization after the fact.

## The requested sequence, now with labels

For each \(s\) the closing transports are obtained from \(r=k-s\). At odd \(k\) retain the parity-admissible \(r\) and multiply \(T(k;r)\) by \(2^{\lfloor k/2\rfloor}\); at even \(k\) multiply by \(2^{k/2-1}\). These counts equal physical loop counts at the displayed orders by the explicit word replay, not by assuming all-order rigidity.

| Tournament order | \(s:\) number of blue loops | Total | Distinct Hamilton-path counts |
|---:|:---|---:|---:|
| 4 | \(1:1\) | 1 | 1 |
| 6 | \(2:2\) | 2 | 2 |
| 8 | \(2:4\) | 4 | 4 |
| 10 | \(1:12,\ 3:12\) | 24 | 22 |
| 12 | \(1:36,\ 3:16,\ 5:36\) | 88 | 87 |
| 14 | \(2:96,\ 4:96,\ 6:96\) | 288 | 288 |

At 10 vertices, the 24 splits into two prime-clock bins of three terraces times four lifts. At 12 vertices the midpoint bin contributes 16 and the ordinary pair contributes 72; the \(\pm1\) endpoint bins are matched by the negation and three-cut operations. At 14 vertices, the three bins of 96 are distinguished by an intrinsic diameter count, and all 288 loops are further separated by their Hamilton-path totals in this census. At order 8 there are four different Hamilton-path counts (621, 637, 653, 657), despite a single diameter bin. The structural distinction is between three choices of **where to cut** and binary choices of **how to lift**. Only the quotient, not an isolated numeral, connects this with the other digit systems.

The cut-and-normalize argument is related to the prior [square-sum reflection lift](../squaresum_ferrers_three_bit_port_lift_20261209/README.md) but makes the seam movable: every cut in its orbit is valid. The older [phase reader](../aliquot20_base9_tournament_phase_decoder_20261209/README.md) separates marked phases from collapsed reports. Here the diameter statistic recovers one coarse bucket, and Hamilton weights recover strictly more without reconstructing the digit word. 


## Setting the intended endpoint before choosing the high digits

The mixed-radix construction doesn't just supply many terraces. Its terminal residue modulo \(ab\) is
\[
 r=y_{b-1}+b(c_{b-1}x_{a-1}+t_{b-1}\bmod a).
\]
Therefore for any fixed low-terrace terminal \(u\) all \(a\) lifts of \(u\) occur, by a unique setting of the last translation. The other translations, coefficients and the outer terrace remain free. In particular the endpoint-bin bound (prime \(p\)) is
\[
 T(pb;r)\ge p^{b-2}C_p(b)\,T(p)\,T(b;r\bmod b)
\]
for \(r\bmod b\ne0\). For general odd \(a\) the analogous lower bound uses the alternating coefficients and drops \(C_p(b)\).

With \(b=2\) every odd \(r\) at \(k=2a\), \(a\) odd, is realized. This is **all arithmetically allowed** endpoints for \(k\equiv2\pmod4\), so every admissible intrinsic diameter bucket occurs at all tournament orders \(4\bmod8\) with \(k\ge2\). At odd order of the folded clock, in particular, every \(r\) that is coprime to at least one prime divisor \(p\mid k\) can be obtained by taking \(b=p\) and using unit symmetry at the prime base (or directly at prime \(k\)). This includes all units, and some nonunits at composite clocks. Nothing here implies every remaining gcd class is attainable.

The [integer replay](replay.js) checks all signed words through folded order 10, the literal closure arrow, cut orbits, degree and diameter buckets, path counts through folded order 7, and 1,920 mixed-radix constructions including repeated factors.
