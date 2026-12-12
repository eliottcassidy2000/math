# A marked-phase ambiguity at every carrier size, with an explicit final probe

The [small-carrier inverse through five](hadamard_crt_smallest_marked_carrier_one_bit_through_five_20261212.md) genuinely needs its extra bit. For every m≥3 and every prime p>18m+8, there are two banks of size 3m, not related by translation or reflection, with the same full pair law and marked row at h=1, whose h=1 overlaps have size m. The two candidates are separated by the single explicit count T(3,3m), with values 3 and 0.

Set H=3m and D=2H+4. Let
```
 A={0,3,6,…,H−6,H},    A'=H−A,    C={0,1,D}.
 B=A+C,                 B'=A'+C.
```
There are m points in A, all multiples of 3; its last gap is 6 and its first gap is 3. Both sums are direct, because the first two copies are disjoint residue classes mod 3 and the final copy lies beyond them. The common integer span is D+H. The prime size ensures there is no wrap for the tests used below and the outer cyclic gap is uniquely longest.

Reflection of A preserves its pair law, so convolution with the pair law of C proves I_B=I_B'. The **physical** adjacency overlaps B∩(B−1) and B'∩(B'−1) are exactly A and A': the only consecutive pairs are the matched points in the first two copies. (Spacing by multiples of 3, rather than merely excluding gaps of one, prevents a spurious 1-pair between the shifted copy and the next unshifted point.) Their crossed reads against B and B' are the same, namely Σ_(c∈C) I_A(k−c) in matching sign convention. Thus the full marked rows agree.

Translation between the banks would have to preserve the endpoints of the uniquely longest gap and is therefore the identity; it cannot exchange A and A'. Reflection would exchange the first and last clusters across that gap. But all consecutive pairs lie in the first cluster of each bank, whereas the isolated final cluster contains none. So they are not dihedral images.

Finally the shifts 3 and H cannot cross between the near cluster and the distant copy, because their gap exceeds H, and inside the near cluster they preserve each copy's residue mod 3. In each A copy, asking for x,x+3,x+H forces x to be the first point and succeeds. In each A' copy the first point is not followed by a point at offset 3, so it fails. Hence the extra read at (3,H) is exactly 3 versus 0. For m=3,4,5 the positive cell at 11 already has the corresponding small size, and this supplies a uniform explicit lower-bound family for the one-bit theorem.
