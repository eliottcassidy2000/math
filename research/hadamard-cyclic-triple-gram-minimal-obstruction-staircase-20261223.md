# Complete minimal Gram obstruction staircase for cyclic triple orbit banks (pass 148)

Directory 000087: operational technology excluded; independent completion of [six-point](https://github.com/eliottcassidy2000/math/commit/68a91c79417d6809462267c49b233a33c6f4ab10) and [five-point](https://github.com/eliottcassidy2000/math/commit/57d963536b6c102df51102d3155884296faf035c) classifications. For the full three-subset Golomb-ruler bank of n>=6 labels, t=e^(−2s), the exact smallest negative Gram principal block size is:

- none for 0<=t<=1/2 (global PSD), also t=1 (all-ones).
- 8 for 1/2<t<=tau7.
- 7 for tau7<t<=1/sqrt2.
- 6 for 1/sqrt2<t<=tau5.
- 5 for tau5<t<1.

Here tau7=.6126798584300591... is unique root in (0,1) of P7=1+6t+12t²+2t³−30t⁴−48t⁵−24t⁶, and tau5=.9034081920188715... from pass146. Endpoints belong to the larger minimum because the smaller block is singular PSD, not negative. The height sequence 8,7,6,5 is now exact, not only near the wall. At t<1/2 all blocks globally positive by pass144.

Seven-point witness: induced cube with one vertex deleted. Actual triples [245,135,034,012,013,024,125] (each string denotes set of three labels). Its close graph has edges 05,06,14,16,24,25,34,35,36, isomorphic to Q3 minus one vertex. Reduced determinant=(det/(1−t)^6) P7. The transformed coefficients (1+z)^6 P7(z/(1+z)) are [1,12,57,130,123,−18,−81], exactly one positive root by Descartes and endpoint opposite signs. It is negative thereafter. The 8-point complete paired cube has negative parity for every t>1/2, as previously proved. Thus only universal 7-point positivity to tau7 needs verification.

## Exact integer finite certificate
Use same graph canonical coding, augmentation, permutation expansion and leading factor removal as pass147. The seven-vertex graph count is 1044. For every reduced determinant C of degree d evaluate its coefficient list in

    1000^d (1+z)^d C(613 z / (1000(1+z))).

Entry j equals sum_{i<=j} C_i binom(d-i,j-i) 613^i 1000^(d-i); this is exact integer arithmetic, no floating-point eigen or root tests. 973 types have all coefficients >=0 (constant positive); they are positive on [0,613/1000), in particular through tau7 (P7(613/1000)<0 by exact substitution). The other 71 types tested for realization by the normalized-ground-label recursion of pass147. Exactly one realizable: canonical code242992, witness above. Remaining 70 are impossible. The following is the explicit excluded list with accepted prefix-node counts; graph coding, ordering and recursion as pass147:

```
128804 15
192312 15
258848 15
259376 15
259840 15
259872 15
259888 15
259896 15
259964 24
261944 24
521464 24
521520 24
522016 24
522020 24
753592 36
782136 24
783920 24
784176 24
786224 33
839216 15
847544 24
976432 36
990720 15
990752 15
990768 15
1007848 15
1009152 15
1009160 15
1009184 15
1009200 15
1009228 24
1011208 24
1011504 24
1012144 24
1014192 36
1014193 36
1023536 24
1023600 24
1041928 24
1041968 24
1042058 36
1046064 36
1046320 36
1048112 21
1308416 24
1308448 24
1308464 24
1308472 24
1308540 45
1310520 33
1400240 36
1400488 24
1474492 36
1486128 36
1701668 36
1736604 36
1736636 36
1815800 36
1832152 36
1832184 36
1832760 36
1879412 36
1896072 24
1896104 24
1896120 33
1900468 21
1946724 24
1998780 21
2062769 21
2094855 21
```

This supplies universal seven-point lower bound: every actual induced graph either one of 973 with positive determinant or the unique cube-minus-vertex exception. All <=6 point blocks strictly positive through tau7, hence no negative eigen concealed behind a positive determinant. At tau7 the exception is PSD singular; at every larger t its determinant is negative. Combined with previously verified thresholds, this proves exact minimal cardinalities.

## Atlas roots
- [First hot ternary binary read](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/cap14-first-hot-ternary-exact-binary-read.md): exact threshold transfers to a smaller named binary bank.
- [Raw Moore parity decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-parity-flip-support-versus-raw-moore-class-decoder.md): raw marked geometry survives a projection that changes available information.
- [CRT four-flip collision histogram](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/crt-collision-types-and-four-flip-reset-histogram.md): exact realized collision types before counting.

Euclid's Pfaffian star-square work makes actual finite directions decisive; Gauss's rank-metric smallest Gram failures motivated classifying all admissible local witnesses. The result is a complete finite comparison-kernel staircase, not a proof of global GRH.
