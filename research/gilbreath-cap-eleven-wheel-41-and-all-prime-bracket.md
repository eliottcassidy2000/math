# Cap eleven is between 136 and 140 in lane zero

The [global wheel through 37](https://github.com/eliottcassidy2000/math/commit/07ce0aefeb0e05383bac3551fc3c630bf78a1f31) has cap-eleven vector \((141,23,13)\). The wheel through 41 has exact vector **\((140,23,13)\)**. Independently, there is a 136-transition lane-zero word that is admissible at **every** prime. Thus the global all-prime-admissible ceiling is in \([136,140]\); the actual consecutive-prime ceiling has the unconditional upper bound 140, but the 136-word is not an actual consecutive-prime witness.

## Global upper certificate with reflected phase trees

Reflect the base half-coordinate wheel by \(i\mapsto-i\) modulo its period \(W=255255\). A physical segment \([\ell,r]\) reflects to one whose first coordinate modulo \(W\) is \(-r\bmod W\). Reversing the half-gap word reverses its third-row sequence, since \(D(a,b,c)=D(c,b,a)\); both the same-lane condition and the inequality veto survive. Under reflection \(i\mapsto c-i\), the omitted residue \(a_p\) moves to \(c-a_p\bmod p\) at each added prime, so enumerating all phase tuples makes the two mirrored segments equivalent for this maximum. This cuts the 22 base segments down to 12 representatives (10 pairs and two fixed segments).

At a self-mirror base segment, \(c=\ell+r\) is a multiple of \(W\). At its first phase, it additionally suffices to take the smaller of \(a_{19}\) and \(c-a_{19}\bmod19\). The later phases are still fully free, because the same reflection permutes those later choices bijectively. No phase reduction is taken in the descendants of non-fixed segments. The remaining search uses [repeated physical cuts](https://github.com/eliottcassidy2000/math/commit/8cb47486848f53fa2409613e7e7f612dc0d632ac), and a child with \(m\) allowed marked sites cannot host more than \(m-4\) transitions. Use only lane zero for the dynamic scans; old lane-one and lane-two witnesses have respectively 27 and 17 sites, too few to cover 41, so they retain their exact maxima.

The [old through-37 winner](https://github.com/eliottcassidy2000/math/commit/07ce0aefeb0e05383bac3551fc3c630bf78a1f31) already certifies a path of length 140 after omitting 4 at 41. Seed the incumbent at 140. The reflected search makes 12,588,2828,1548,567,86,57 dynamic scans at base and the successive added primes 19,23,29,31,37,41, and never increases the incumbent. The cap through 37 handles all small actual starting primes through 37. At 41 the next four half-gaps are \(1,2,3,3\), giving \(D\)-values \(0,1\), so that start cannot begin a valid transition either.

[Standalone global replay](https://github.com/eliottcassidy2000/math/blob/cef8aa22e7d8ef238b5d8f4ed75e25c32af221d2/research/gilbreath-cap-eleven-wheel-41-reflection-replay.js).

## Exact all-prime lower witness

Look in the old winning segment \([65578,67387]\) with omissions \((4,3,27,28,35,4)\) at \((19,23,29,31,37,41)\). The sole maximizing 140-word in this **one** segment covers both 43 and 47. But backtracking a few layers below the maximum, while pruning partial site sets that already cover an extra prime, finds a 136-word admissible at every prime.

For reproduction, store \(z\), one plus the maximum transition count, at each endpoint and last three gaps. Seed a valid triple at \(z=1\); append with the same-lane, different-value condition. For target \(L\), start backward recursion at states with \(z\ge L+1\). At remaining depth \(k>0\) only descend to a predecessor with \(z\ge k\), a legal transition, and a newly exposed site that does not complete any residue wheel \(41<p\le L+4\). The numeric cutoff is exhaustive because a word at this target has \(L+4\) sites. At depth zero accept the initial triple. In this segment/phase the recorded trials were:

| target | eligible end states visited | backtrack calls | any admissible |
|---:|---:|---:|:---:|
| 140 | 1 | 128 | no |
| 139 | 2 | 255 | no |
| 138 | 4 | 672 | no |
| 137 | 6 | 1087 | no |
| 136 | 7 | 1670 | yes |

The positive word starts at half-coordinate 66328 in this local frame, and is

```
10,11,7,3,2,1,11,4,5,4,11,1,5,9,10,9,2,9,10,11,4,11,10,9,5,1,8,7,8,1,5,1,11,4,11,7,3,2,3,7,11,4,11,10,11,4,11,10,9,5,9,10,11,4,11,10,11,1,5,4,11,4,5,4,11,1,5,4,11,7,11,4,3,2,6,10,11,1,8,1,11,7,8,7,11,1,11,4,5,4,11,1,5,4,11,7,11,4,5,1,11,10,9,2,9,10,6,2,1,11,1,2,3,7,11,4,5,1,11,10,11,7,3,2,1,5,1,8,1,11,10,9,2,9,10,9,5,9,10
```

To independently check it, take its consecutive cumulative offsets from zero. For every prime \(\le140\) check that the offset residues are not the whole field (for actual prime coordinates multiply those offsets by two, and mod 2 is automatic). Every larger prime has more residue classes than there are sites. This supplies the lower endpoint globally. The local search proves the maximum **inside this chosen segment/phase** is 136, not that other segments fail at 137–140.

## Atlas transfers

- [Exact marked orbit gluing](https://github.com/eliottcassidy2000/math/blob/002fabd78610fec5e7a7e48458506d28a7e81891/research/collatz-winning-pair-exact-dyadic-rung-fibers.md) transports the marked phase under reflection; here every prime phase must be mirrored by the same affine map.
- [Rooting versus converse](https://github.com/eliottcassidy2000/math/blob/d10cf4dd6a0311427b4c003cb04651655e4ebc95/research/first-42-tournament-sizing-root-converse-burnside.md) separates moving pairs from fixed classes. The two fixed wheel segments admit an additional first-phase pairing, unlike an arbitrary representative.
- [Private-owner transport](https://github.com/eliottcassidy2000/math/commit/ed019a27bf7a6ab722d3e876eab4c928a7f2eb7e) tracks physical residues before declaring coverage. The backward certificate tests all uncovered higher-prime classes against the same path, not against independent maximizing paths.
