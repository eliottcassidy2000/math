# The raw seam runner-up has two exact words and a different limiting address

[Hadamard's two eventual raw minima](https://github.com/eliottcassidy2000/math/blob/7a6a7aabfa46d9e2e712bb3453ec042737a76461/research/hadamard-erdos-two-eventually-exact-raw-seam-minimizers.md) tie. The **second distinct** nonzero magnitude also eventually has exactly two marked words. From the original pure-v start (0,4,0), with repeat/switch length L, they are
```
BBA B^(L−5) AB,    BBA B^(L−8) ABBAB.
```
Their normalized magnitude divided by the minimum tends to
```
ρ = (24+16/λ)/λ³ = 1.03859805265…,
λ³=4λ+16, λ>0.
```
Both tend spatially to 31/24, at distance 1/192 from the exact-balance closure. The raw minima instead approach 4/3. Relative or normalized near misses rank still differently.

## Prefix cost: the first repeat must follow precisely two switches

Normalize A and B by λ throughout the proof, use the right Perron functional Q(u,v,w)=λu+v+(4/λ)w and left Perron row ℓ=(1/λ,1,4/λ²). [Heraclitus's uniform gain proof](https://github.com/eliottcassidy2000/math/blob/35cdaf172e4beaf375d71b848b1a1fb0df8ae308/research/heraclitus-erdos-omission-sharp-nonzero-dyadic-seam-gap.md) shows Q never decreases and each A raises it by a uniform factor at least 1+1/200 on reachable states. Only the pure-v start has Q=4; the others cost more than twice 4. From the pure-v start, the first A following k switches costs Q((0,4,0)B^k A)/4. For k=0,…,6 the values to three decimals are 2.404,1.315,1.039,1.933,1.195,1.425,1.614. For k≥7, (0,4,0)B^7≥1.27ℓ componentwise, and B preserves that inequality. Consequently the cost is at least 1.27Q(ℓA)/4>1.17. All these finite inequalities follow by substitution using 3.04275<λ<3.04277. The unique least cost with any repeat in the prefix is therefore at k=2, exactly ρ: in unnormalized coordinates BBA sends (0,4,0) to (0,96,16). Equality requires no second repeat in the prefix.

## Suffix cost: there is a strict gap after the minimum

[Cauchy's suffix comparison](https://github.com/eliottcassidy2000/math/blob/453dac85276f3e199bfd4109b02f9dafe6df3c31/research/cauchy-erdos-dyadic-raw-gap-exact-perron-constant.md) gives magnitude >1 for terminal types other than AB; the minimum suffix magnitude is 16/λ³. In the remaining type AB the ratio to that minimum is λu, with u measured immediately before AB in a word from ℓ. Define deviations
```
 U=u−1/λ, V=v−1, S=u+w−λ/4.
 A: (U,V,S) ↦ (4U/λ+a, 6V/λ+b, (4U+V)/λ)
 B: (U,V,S) ↦ (V/λ,4S/λ,(4U+V)/λ)
 a=(4−λ)/λ², b=6/λ−1.
```
They are nonnegative. We claim positive U is at least 1/20 and positive V at least λ/20 throughout.

After a first A, the deviation row has only the zero S; a further A makes all coordinates positive, and B permutes the possible single zero S→V→U before eliminating it. Thus a nonzero row with V=0 or U=0 must be respectively the first-A row followed by one or two B's. Their other coordinates are fixed, and 16U+4V in either of those two cases is greater than λ³/20. When both U,V are positive, the induction bounds imply the same inequality via 16+4λ=λ³. If both are zero, the entire deviation row is zero.

For the inductive step, examine the last A and the number j of B's following it. Starting immediately after that A, the deviation row dominates (a,b,0). Its j=0,1,2,3,4,5 all-B iterates have respective (U,V) bounds
```
(.10339,.97189), (.31941,0), (0,.59857),
(.19672,.55199), (.18141,.25860), (.08499,.57845)
```
(rounding down). The sixth iterate dominates (1/λ,1,λ/4)/3, which is fixed under the homogeneous deviation B. So all these positive entries already meet the induction thresholds. The potentially zero lower bounds are V at j=1 and U at j=2. Their actual values are (16U+4V)/λ² and (16U+4V)/λ³ respectively, with U,V taken **before** the last A. The previous paragraph proves exactly the needed lower bounds when positive. This proves the claim. Thus the next possible positive suffix magnitude after the optimum has ratio at least 1+λ/20>1.15, larger than ρ. The only suffixes attaining the lowest value are the two families from Hadamard's equality argument, namely B^k AB and B^k ABBAB.

## Why this prices the actual runner-up

Heraclitus's lower bound |row·g|≥cλ^L(1+1/200)^#{A} for nonzero reads ensures that every sequence with normalized value bounded has a bounded number of repeats. Pass to a subsequence on which each B-run length stabilizes or diverges and take the **last** diverging run. The bounded suffix after it has a fixed word W and the Perron projection gives the normalized limit as (lim prefix Q)·|ℓWg|/(ℓq). The prefix Q limit exists along this subsequence by Perron convergence in each diverging run. The suffix value is nonzero by the same uniform lower bound. Prefix Q is 4 only with the pure-v start and no A, at least 4ρ with any A, and equals 4ρ only with bounded prefix BBA followed by switches; the uniform gain excludes further A's. The suffix gap now shows that below or at ρ times the minimum, the only possible asymptotic templates are the two true minima and the two stated runner-ups. This subsequence reasoning also excludes any endlessly recurring extra word at or below the runner-up: its limit would force one of those exact eventually fixed end patterns. No explicit first valid L is claimed; there are finite exceptions.

The two runner-ups tie at every L at which both are defined, since B³ and ABB read the same first coordinate on **any** input. Explicitly their magnitude is 16 times the first coordinate of (0,96,16) B^(L−5) in unnormalized coordinates. This sequence obeys the same cubic recurrence as the minimum, with seeds at L=5,6,7 of 0,1536,1024. The (1,0) chart's prefix BBA gives binary fractional digits 0100 before the long alternating tail. Its limit is 1+1/4+1/24=31/24. From the [exact closure coordinates](https://github.com/eliottcassidy2000/math/blob/ee21199e8621f6363234d42542f142fc53e5c50c/research/euler-omission-balanced-seam-accumulation.md) the nearest point is 83/64, the first point above 31/24, at distance 1/192. These are raw seam reads in the reference host, not bounds on unrestricted Erdős problems.
