# The fourth coefficient caps the eight-shallow dyadic repair

This gives a finite ceiling in the [open eight-slip branch](https://github.com/eliottcassidy2000/math/blob/8568c547f4f8d1d71e2de7df3e2638e3c691b457/research/roth-dyadic-four-shallow-slips-and-deep-moment-bits.md). In its literal product model, take exactly eight shallow entries of depth e and any fixed deeper tape. Write the normalized entries as 1+2z_i and 2v_j. Put Z=sum z_i, S=sum v_j, and let B_l be their elementary coefficients. The effective depth min_l(el+v₂(l)+v₂(B_l)) is **at most 4e+3** on every such packet. This upper bound is sharp on the passing branch for one fixed deeper normalized slip 8 and e=1,2,3,4.

The first coefficient is 8+2(Z+S). Expanding the generating product modulo 4 gives
```
Σ B_l t^l = (1+t)^8 + 2Zt(1+t)^7 + 2St(1+t)^8 (mod 4).
```
Indeed every product of two correction terms contains 4. At l=4 the three binomial weights are 70,35,56, so B_4≡2+2Z (mod 4). On the open eight-slip branch S≡0 mod 4. If Z is odd then the first coefficient has valuation one and the depth is at most e+1. Otherwise B_4 has valuation exactly one, so the fourth slot forces 4e+v₂(4)+1=4e+3. For general even S the same argument works. If S is odd, the square-sum obstruction in the linked result already forces 2e+2. Thus no adjustment of higher moments can evade the fourth ceiling.

For deeper normalized slip 8, S=4 and the source bit b is zero. The following integer witnesses attain the ceiling; the final deeper 8 is omitted in the displayed tuple. Actual displacements are the entries times 2^e. The first coefficient vanishes exactly in all cases.
```
e=1  (-9,-9,-9,-9,-9,-7,-7,51)   v₂(B₂),v₂(B₃),v₂(B₄) = 4,6,1
e=2  (-9,-9,-9,-9,-9,-7,-5,49)   v₂(B₂),v₂(B₃),v₂(B₄) = 6,7,1
e=3  (-9,-9,-9,-9,-7,-1,3,33)    v₂(B₂),v₂(B₃),v₂(B₄) = 8,6,1
e=4  (-5,1,7,7,7,7,9,-41)       v₂(B₂),v₂(B₃),v₂(B₄) = 10,7,1
```
In every case the last five valuations, at indices 5 through 9, are 3,3,4,0,3 respectively, so none binds earlier. Values were checked by multiplying the nine linear factors with exact integer coefficients. Thus the remaining lifting problem for arbitrary later e/deeper tapes is not an unbounded search over the first live moment: it is whether the first, second and third coefficients can be lifted to the explicit thresholds 3e+3, 2e+2 and e+3, respectively. The fourth already bounds the optimum. Once those three thresholds hold, the later terms cannot undercut 4e+3: B_5 and B_7 are even, B_5 is divisible by 4 since the mod-4 displayed expansion has fifth binomial weights 56,35,70 with Z even, B_6 is even with v₂(6)=1, and indices ≥8 clear the depth directly. (At e=1 the only later potential deficit is index 5, which the same mod-4 test settles.)

Archive crosswalk: [residue-tree moment lift](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/residue-tree-precision/moment-design-lift.md), [filtered Witt grids](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/witt-affine-congruence-grid-filtered-rank.md), [absolute shtuka problem docket](https://github.com/eliottcassidy2000/each-problem/tree/main/absolute-shtuka), [mixed-length Roth jets](https://github.com/eliottcassidy2000/math/blob/6bfe83477462fef5c37c3ca45e4e9737983b878c/research/ramanujan_roth_coset_jet_mixed_precision_exact_reduction_20261215.md), and [8 ledger](https://github.com/eliottcassidy2000/numerology/tree/main/8) (numeral only). This is a local packet test, not membership in the full terminal filtration or a prime-2 wall bound.
