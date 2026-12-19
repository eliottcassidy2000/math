# An asymmetric middle gluing closes on three marked path counts

[Weil's reversed mirror-pair construction](https://github.com/eliottcassidy2000/math/blob/75a1138d35213dd31a4f918455e5429e89238dcd/research/weil-chan-pak-one-reversed-mirror-pair.md) used two equal converse shores. Allow different shores. For a tournament Q marked at u, let h be its Hamilton count, k count ordered two-path covers (P,R) with P possibly empty and R starting at u, and e count Hamilton paths ending at u.

Given marked A,a and Q,u, form A + {c} + Q^op as an ordered sum, then reverse the seam u'→a, where u' is the copy of u in Q^op (the direction after reversal is from right to left). The full count is
```
h_A h_Q + 2 k_A k_Q.
```
A path that ignores the reverse seam is just an original path (the deleted forward arc was not used because of c). A path using the reverse seam produces two blocks on each shore, one shore ending and the other beginning at the named seam. Reverse the right blocks to read exactly k_Q. The middle vertex has exactly two slots, even with empty outside blocks.

## Three exact operations, including strong outputs

For the one-vertex right shore, call its vertex b and use the construction on Q + {c} + {b}, with b→u. It takes h to h+2k. The new mark can be chosen in two ways. Adding an ordinary sink and keeping the old mark is a third operation:
```
B: mark b   (h,k,e) → (h+2k, h+2k, h)
C: mark c   (h,k,e) → (h+2k, 2h+2k−e, k)
D: add sink (h,k,e) → (h,    2k,      0).
```
For B, a two-cover's second path starting at b is either the singleton (h choices on Q+c) or begins b→u. In the latter case c goes at the end of either block, giving 2k. The paths ending at b are all original h paths. For C, the second path is either c, c→b, or c→b→u followed by its Q block. The three contributions to its k are h−e+k, h, k: deleting c gives Q+b with one reverse edge, counted by original paths not ending at u followed by b or by a two-cover split at b→u. Full paths ending c must use that reverse edge and have the seam at the end, giving e'=k. For D, the sink can sit at the end of either cover block and the old mark cannot end a Hamilton path. These proofs require no symmetry.

Starting with (1,1,1) at a singleton, the chosen mark can reach the entire tournament at every step: D preserves this, and in a B or C output b→u and c→b give the mark access to Q. A B or C output is in fact strong, since every Q vertex reaches c and the two new vertices reach Q. Therefore the explicit three-register recurrence constructs strong Chan–Pak witnesses, including h≡7 mod 8 rather than just square-plus-twice-square residue classes. For example BCB gives 31 and DBCDB gives 91 (apply operations from left to right). It does not establish eventual coverage: the constrained reachable triples, not just the formal congruence, remain the issue.

Archive parallels: [the one-variable mirror cut](https://github.com/eliottcassidy2000/math/blob/1cd595d0e0ca9f8d44809552c91bce3a0392f38f/research/chan-pak-single-variable-mirror-owner-weighted-cut.md) shows why keeping only a folded count misses the full answer; the [marked Collatz tower](https://github.com/eliottcassidy2000/math/blob/3e0623e56f136ff0f37728b4561f2cfc7c8fe65a/research/collatz-automorphism-loop-stable-retract-and-affine-obstructions.md) is a separate example where a map on one scalar cannot substitute for its marked state; the [Rule 150 moment transfer](https://github.com/eliottcassidy2000/math/blob/804a1f8d641db0d6ee5cd424f16b10d449b6614d/research/rule150-active-lanes-second-moment-and-moment-transfer.md) inspires looking for a small closed register rather than discarding the third count.

## Every dyadic residue occurs among strong tournaments at quadratic size

The same recursion gives an unconditional statement stronger than finite residue searches: for every r≥3 and every odd a mod 2^r, there is a **strong tournament on at most 9+(r−3)(r+4)/2 vertices** with full count congruent to a. Choose the initial word BB, B, DB, or BCB for target residues 1,3,5,7 modulo 8 respectively. Their path counts are 9,3,5,31, and their orders are at most 7 (the bound 9 is a uniform cushion). Each ends with B, hence the marked state has k=h. For j=3,…,r−1, if the current jth bit disagrees with the target, append D^(j−1)B. This multiplies h by 1+2^j, because the D steps double k without changing h. Since h is odd, the multiplication toggles precisely bit j modulo 2^(j+1), preserving all lower bits. The block costs j+1 new vertices and returns to the state k=h. Every intermediate B output, and hence the final one, is strong. The sum of block costs is at most Σ_(j=3)^(r−1)(j+1)=(r−3)(r+4)/2.

This removes every *congruence* obstruction modulo powers of two for the full counts in this asymmetric lane. It does not give every actual integer: the positive compositions can overshoot the target, and this construction retains only its low bits. The two new mark transitions above were independently checked by subset DP on all 285 labeled marked tournaments through order four, including nonstrong inputs.
