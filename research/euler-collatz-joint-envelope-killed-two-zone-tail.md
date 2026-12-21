# Charging only surviving branches improves the all-depth Collatz envelope bound

For the [joint slope-and-charge envelope](./collatz-joint-forward-envelope-optimal-menu-exponential-tail.md), put
```
W=max(((λ+1)/λ)A, A+B/b).
```
It certifies the prefix exactly when W≤1. Initially W=1+1/λ. An even step halves W exactly, and an odd step gives W'≤1.5W+1/(2b). Thus on an uncertified state with **1<W≤2**, the even branch is always killed and contributes zero to the survivor moment. On the other hand, with **W>2**, the odd step has ratio less than 1.5+1/(4b), rather than the old 1.5+1/(2b).

For q>0 the fractional moment of the killed process therefore contracts by at most
```
R_b(q) = max(
  (1.5+1/(2b))^q / 2,
  ((1/2)^q + (1.5+1/(4b))^q)/2
).
```
This gives Pr(not certified by l) ≤ (1+1/λ)^q R_b(q)^l for fair shortcut parity words on the marked dyadic cylinder. Proof: multiply each conditional fractional-moment bound by the event that all preceding prefixes survived, then iterate. No condition is imposed on the measure after a path is killed.

At b=5 take q≈0.4051977441, which minimizes the second expression. The low-zone term is only ≈0.604894, whereas the controlling rate is **0.9747281373**, strictly smaller than the prior 0.9816537378. This is an upper bound, not a sharp counting exponent. For example the improvement in the exponential factor is approximately 0.0008417407766186416 at l=1000 relative to the previous bound (before the initial prefactors).

The improvement does not enlarge the actual certificate menu, or show that the residue set contains no positive integer. It costs no extra phase read: the one-bit division into low and high zones is read from the same affine pair.
