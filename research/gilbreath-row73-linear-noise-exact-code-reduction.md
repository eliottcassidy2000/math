# Row 73 noisy XOR reports reduce exactly to dimension-five linear codes

Take the finite cap-36 panel with eight supplied off-wall rows and the same separate wall-startup certificate. The [five-report reset](https://github.com/eliottcassidy2000/math/blob/604322b8e8d4fb9d664da45f2e92d0bd2f26095e/research/gilbreath-row73-exact-five-report-reset.md) uses seven physical bits. The [five disjoint rejoining splices](https://github.com/eliottcassidy2000/math/blob/9e20032440601081e47b8d0e8b4f1cba0119ab27/research/heraclitus-gilbreath-row73-five-and-row72-seven-independent-splices.md) give a dimension-five space of raw discrepancies whose nonzero vectors all have hot row 73.

For any desired report distance d≥1, the minimum number of binary XOR reports is **exactly** the least length of a binary linear code of dimension five and minimum distance at least d. All upper bounds use the same seven physical cells as the clean reset, regardless of report noise budget. Reports may reuse previously acquired bits; noise is applied to reports, not to the underlying measurements. No address range restriction is added.

For necessity, restrict any linear bank to the five-dimensional splice space. Its restriction is injective for positive distance and has minimum weight at least d, because every nonzero splice combination is bad. For sufficiency, take the five clean XOR outputs, then apply a generator map of any such code. Every hot history differs from the true output on at least one of the five bits, so it differs from the coded output in at least d positions. Each coded output is again an XOR of original physical bits.

| Channel requirement | Distance | Exact number of reports |
| --- | ---: | ---: |
| clean | 1 | 5 |
| one erasure | 2 | 6 |
| one wrong report, or two erasures | 3 | 9 |
| one wrong plus one erasure, or three erasures | 4 | 10 |

Distance two uses a parity extension, and all five-dimensional codes with only five coordinates contain a unit vector. For distance three, length eight is impossible by the disjoint radius-one sphere bound: 32(1+8)>2⁸. Shorter codes could be zero-padded to length eight. To attain nine, use any nine distinct nonzero four-bit columns spanning four dimensions (for example the binary expansions of 1 through 9) as the parity-check matrix. No one or two columns sum to zero. Extending that code by total parity gives length ten and distance at least four. Length nine at distance four would puncture to length eight at distance three with dimension still five, contradicting the bound.

This separates the 6–7-cell physical-support question from the exact number of robust reports. It does not address upstream errors on a shared physical bit: such an error may flip several encoded reports. It also does not supply an infinite Gilbreath argument.