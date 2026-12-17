# Exact common-square density on a full dyadic disk

A fixed reverse tape can have a terminal single-square rate of 1/6. For a conjunction on one full marked disk the rate can be much smaller. Here is an exact finite density rule for affine reads, with sharp constants for two reads. It does not assert that the extremal affine banks occur in the marked Collatz family.

Write the reads as 2^a_i u_i(T−r_i), r_i all in a full disk of depth s, with odd u_i. Repeated roots with the same slope square class are redundant; differing square classes at the same root force T=r_i and give measure zero. Otherwise assume at least two distinct roots, and let h be the largest valuation of a root difference. Put H=h−s.

Partition the disk at depth N=h+3. A cell contains at most one root; more strongly, at most one root is in its depth-(h+1) ancestor. For every other root, its read's valuation and unit mod 8 are already fixed on the cell. Reject if a fixed read fails. If all are fixed and pass, charge 12. For the remaining possible nonconstant read the following charges give its conditional passing probability times 12:

- If the root lies in the cell, charge 2 when N+a_i is even and 1 when N+a_i is odd. A uniform element of 2^m Z_2 is a square with probability 1/6 for even m and 1/12 for odd m: sum the even-valuation shells and use the one good odd residue modulo 8.
- Otherwise let b=v_2(T−r_i)<N. Charge zero if b+a_i is odd or if its known unit digits disagree with 1 mod 8. If they agree, charge 12, 6 or 3 according as 3, 2 or 1 unit digits are known. The missing digits are uniform by affineness.

Divide the total charge by 12*2^(H+3). Thus positive conditional density has an exact granularity and a uniform lower bound 1/(12*2^(H+3)), not just a finite existence test.

## Sharp minimum for two distinct roots

The least positive density is exactly
```
1/(12*2^(H+3))       if H<=3,
2/(12*2^(H+3))       if H>=4.
```

For sharpness when H<=3, translate and normalize the shared scale so r1=0, r2=2^H in the full normalized disk Z_2. Use same positive odd unit 1 on both reads and same slope parity H mod 2 (equivalently the actual slope parity compensates the unnormalized h). At a distance k<H from the first root, a valuation-parity match requires k=H−2 if any, and the two odd units then differ by 4 mod 8. Inside the split, in the variable z=T/2^H the two square tests become z and z−1. On the even side they cannot both pass, and on the odd side exactly the cylinder z=1 mod 8 contributes, with conditional density 1/12.

For the lower bound when H>=4, a total charge of one would have to come solely from a root-centered depth-(h+3) cell with odd N+a. Write that root as r1 and delta=(r2−r1)/2^h, odd. At this root we need h+a even, h+b even, and −u_2 delta=1 mod 8. Now test q=u_1 delta mod 8.
- q=1: the other root-centered cell also passes its outside test and gives another unit of charge.
- q=5: take T=r2+2^(h+2) mod 2^(h+3). The outside read has leading odd unit q+4=1 mod 8; the inside read has even valuation and can pass on a refinement of that cell.
- q=3: try valuation h−2 below the split. The two scaled odd factors differ by 4, and u_1/u_2=5 mod 8, so choosing the first read's odd unit equal to 1 makes the second a square too.
- q=7: try valuation h−4. The two scaled odd factors agree mod 8 and u_1/u_2=1 mod 8. Again both pass.
All candidate annuli are in the original disk, and the last three cases add positive charge outside the original root-centered cell. Conversely use normalized reads z and 2(1−z) after the scale at separation is removed up to squares: their opposite slope parities rule out every annulus below the split; the only live cylinder is z=1 mod 8, with conditional probability 1/6. This attains charge two.

This separates *existence*, *precision to veto*, and *density among the surviving seeds*. A fixed single-read probability cannot be multiplied across reads of the same exponent.
