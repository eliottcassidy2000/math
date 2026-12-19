# Seven gaps: actual consecutive primes defeat a parity-and-boundary audit

Two genuine consecutive-prime windows give the same seven top half-gap parities, both endpoint half-gaps, total span, and every left-wall height through depth five. Only one first crosses 2 at depth six. This answers the width-seven readout question for this specific bank, not for every fresh-comparison scheme.

| Start | Half-gap word | Left wall, depths 0 through 6 |
|---:|---|---|
| 2129507 | (1,2,4,3,5,6,1) | (1,1,1,0,0,0,3) |
| 467627 | (1,2,4,5,3,6,1) | (1,1,1,0,0,0,1) |

Both windows have span 44, actual gap cap 12, exactly two gaps strictly greater than 8, and equal full gap inventories. They differ by swapping the adjacent middle half-gaps 3 and 5. The common wall parity is (1,1,1,0,0,0,1), also forced by the common top parity via Pascal XOR. In the marked four-vertex chart, the parity report therefore agrees but the terminal height-overflow flag differs. One signed comparison of the two middle half-gaps distinguishes this particular pair. Equivalently, the center's marked partial sum differs by 4 in actual offsets, and retaining that one partial-sum mark decodes this example.

## Consecutiveness certificate

The first block is 2129507, 2129509, 2129513, 2129521, 2129527, 2129537, 2129549, 2129551. The second is 467627, 467629, 467633, 467641, 467651, 467657, 467669, 467671. The listed sites pass trial division by every integer from 2 through their square root. Nonlisted odd sites have the following offset:factor certificates:

- First: 4:3, 8:5, 10:3, 12:7, 16:3, 18:5, 22:3, 24:83, 26:7, 28:3, 32:17, 34:3, 36:13, 38:5, 40:3.
- Second: 4:3, 8:5, 10:3, 12:193, 16:3, 18:5, 20:19, 22:3, 26:17, 28:3, 32:23, 34:3, 36:7, 38:5, 40:3.

Apply the ordinary absolute-difference recurrence to the stated half-gap words to replay the walls. This is a translated local cone; it is not a failure on the leftmost column of the full prime array, so it does not refute Gilbreath's conjecture.
