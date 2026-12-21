# Joint raw high-bit reports: late prefix frontier

Use the same 92 exceptional edges, exact payment demands, raw residue inputs and filtered completion model as [the two fixed raw high marks](https://github.com/eliottcassidy2000/abstract-structures/blob/9b23afcb8d71197798af7546a25bf2404a8139c1/concepts/marked-path-jet-comparison/gilbreath-six-bit-payments-two-raw-high-marks.md). Instead of separate high-bit addresses, allow fixed XORs of them, evaluated as individual reports on the actual raw tape. This counts reports rather than physical observations.

For 12, 13, 14, 15 output residues checked, the numbers of XOR reports are exactly **4, 3, 2, 1**. To replay, in the linked source's completion loop insert each raw difference mask into a separate set for every prefix i≤c, only after the h≥e.q rejection. For these final four prefix lengths all the difference masks are supported on raw addresses 11..14. Shifting right by 11, they are:
```
12: every nonzero 4-bit word
13: 1 2 4 5 6 8 9 10 12 13 14
14: 1 4 8 9
15: 1 8
```
A bank works exactly when its kernel avoids that row. At 12 the kernel must be zero. At 13 the allowed nonzero kernel elements are 3,7,11,15, all of odd residue modulo 4; the XOR of any two is forbidden, so dimension one is best. At 14, masks 1,8,9 form the three nonzero points of a plane, which no single linear form can send all to 1; rows 5 and 8 suffice. At 15, the single row 9 works and is necessary. Explicit report masks at 12 and 13 are (1,2,4,8) and (3,4,8). Multiply masks by 2048 to restore the raw address convention.

In particular with all 15 output residues, the two named high bits compress to **their XOR**, and checking the fifteenth residue is necessary for any single linear report (all earlier prefixes include the obstructing plane). This is post-processing on the conditional residue model, not a new primality or renewal estimate.
