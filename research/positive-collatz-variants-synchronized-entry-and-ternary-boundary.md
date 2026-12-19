# Same parity prefix and same first-entry time, with three positive destinations

The [TT rigidity transfer to generalized shortcut graphs](https://github.com/eliottcassidy2000/math/blob/4d65d00fc7c4eb05819a49311e26af987d7d7098/research/cauchy-tt-rigidity-generalized-collatz-active-inverse-tree.md) shows that the positive 5x+1 graph is rigid even with several positive cycles. The [signed exact-entrance construction](https://github.com/eliottcassidy2000/math/blob/43cee5b731a84e62169d9dbeaeb3bed7b2abd38c/research/collatz-parity-cylinder-exact-cycle-entrance-progression.md) can be sharpened there to an all-positive example, with an exact two-to-three-odd-step boundary for its pure-halving completion method.

## Three synchronized positive first entries in the rigid 5x+1 graph

For the shortcut using (5x+1)/2 on odd x, use these three cycles and their odd-predecessor entry marks:

| cycle | selected entry |
|---|---:|
| 1,3,8,4,2 | 8 |
| 13,33,83,208,104,52,26 | 33 |
| 17,43,108,54,27,68,34 | 108 |

All three entry values are 8 mod 25. Thus for **every finite parity prefix with at most two odd steps**, they support simultaneous first entries at the very same time. Precisely, if the prefix has length m, s odd steps, start residue r modulo 2^m, and b=T^m(r), choose j≥0 with 2^j z≡b mod 5^s and put `x=r+2^m(2^j z-b)/5^s`. The three z choose the same exponent class. The order of 2 mod 5^s is 4·5^(s−1) for s≥1, since 2^4−1=15. For large j the prefix avoids the three cycles and then a pure halving tail first enters at its indicated z, since z's cycle predecessor is odd.

For the word 110, r=1, b=4, e≡19 mod 20. The starts **1,342,177; 5,536,481; 18,119,393** first enter the three respective cycles at **step 22**. Their prefix is 110 in every case. There are analogous triples of arbitrarily large starts at entry times 22+20h.

For s≥3, **not even two** of these cycles can synchronize by this method for one common prefix and exponent. The full sets of odd-successor marks are {3,8}, {33,83,208}, and {43,108,68}; their residues modulo 125 are pairwise disjoint. A common exponent would require matching residues modulo 5^s. This is a precise obstruction to the pure-halving carrier, not to other ways of reaching the cycles.

## Unbounded synchronization in the offset-only family

In the [offset-only systems](https://github.com/eliottcassidy2000/math/blob/75d95ab31162973355ebb50cbbca989f58ed6dc6/research/riemann-tt-identical-shortcut-families-with-exact-basin-spectra.md) with odd step (x+b)/2, every trajectory in [1,b] is already on a cycle. Every trapped cycle has an odd vertex; its successor z lies in (b/2,b]. On any chosen prefix cylinder of length m, the affine formula is T^m(r+2^m v)=T^m(r)+v, with no congruence obstruction. Pick any j≥1 and choose v=2^j z−T^m(r). The start is positive: T^m(r)≤b for 0≤r<2^m, by expanding the affine numerator, whose offset is at most b(2^m−1). The endpoint after the prefix is >b; hence every earlier point was also outside the invariant trap. It first enters [1,b] exactly at time m+j, at z. Thus for each fixed prefix and each j≥1, **every** positive cycle in the system has a start with those same observations. In the Mersenne examples the number of distinct possible destinations is unbounded.

The 5x+1 example is the relevant one when retaining full graph rigidity. Neither example claims multiple positive cycles for 3x+1.
