# A self-contained degree-three support ceiling closes the large Fermat rungs

Combine [Hardy's Pascal ceiling](hardy-odd-hypersimplex-boolean-gauge-pascal-ceiling.md) with [the prime-power support floor](shannon-prime-power-halfweight-boolean-gauge-junta-obstruction.md). The missing ingredient is a small-degree slice support bound, which can be proved directly without a general junta theorem.

**Theorem.** If m is an odd prime power, m=2^a+1 and m>=96, the only regular Boolean gauges of the parity-intersection kernel on complementary m-subsets are the 2m coordinate gauges (projectively). In particular this holds at m=257 and m=65537. At m=5 and 17 this argument does not determine the cubic level. The theorem is about the sign-gauge system, not primality of future Fermat numbers.

## 1. Minimum mass of a nonzero low-degree function

On the balanced k-of-2k slice, a nonzero real polynomial function of degree at most d<=k has nonzero probability at least 4^(-d). Induct on d. If constant this is immediate. Otherwise some transposition of names changes the function (the slice is connected by exchanges). For a fixed transposed pair, restrict to one present and one absent. The difference of the two values is a nonzero polynomial function of degree <=d-1 on the balanced (k-1)-of-(2k-2) slice: in a multilinear representative, terms not containing exactly one of the two exchanged labels cancel. By induction the difference is nonzero on at least 4^(-(d-1)) of the remaining configurations. At least one of the two original values is then nonzero. The probability the two positions differ is k/(2k-1), greater than 1/2. This proves the claimed bound (strict at a nonconstant inductive step).

## 2. Relevant transpositions of a cubic Boolean function

For f taking values +/-1 on the m-of-2m slice, call a pair relevant if its transposition changes f somewhere. A relevant pair has disagreement probability greater than 1/32 for degree <=3: the difference on the remaining slice has degree <=2 and support >=1/16; multiply by m/(2m-1)>1/2.

Let L=sum over all transpositions of (I-T). On degree-j containment indicators f_J=1[J⊆A],
L f_J=j(2m-j+1)f_J-(m-j+1) sum_{i∈J} f_{J\{i}}.
This follows by counting single exchanges when A contains J or misses exactly one element; in all other cases both sides vanish. The containment filtration is nested, L self-adjoint, and L therefore acts by j(2m-j+1) on the jth orthogonal layer. A degree <=3 Boolean function has norm one and
sum_pairs P(f(A)≠f(TA)) = <f,Lf>/2 <= (6m-6)/2=3m-3.
Thus the number of relevant pairs is strictly less than 96m (indeed <=96m-96 with strict inequality for the per-pair bound).

## 3. Concatenate the two support bounds

Declare two coordinates equivalent if swapping them leaves f invariant. This is an equivalence relation: transpositions (ab),(bc) generate (ac). Relevant pairs therefore form a complete multipartite graph. If every equivalence class has size <=m, its edge count is at least m² (since sum class sizes² <=m*2m). For m>=96 this contradicts the preceding bound. Some class has size >m. The function is invariant under its full symmetric group, so on the slice the values depend only on coordinates outside that class: at most m-1 labels, since the number selected inside is determined by the total weight. This contradicts the prime-power support floor for any f orthogonal to constants and to every coordinate.

Hardy's ceiling for m=2^a+1 allows only odd layer 1 or 3. The result just proved excludes layer 3. The coordinate rigidity theorem identifies all layer-1 Boolean vectors as the coordinate membership characters. This proves the statement. All inequalities used here apply on the actual slice and do not assume independent bits.

## Sign convention and scope

The parity kernel is S(A,B)=(-1)^|A∩B| with arbitrary choice of representative, diagonal removed. The separate geometric majority kernel has its own optimality theorem from Hadamard. This argument uses parity and excludes higher *regular gauges*, not just nonoptimal ones, at the stated large Fermat-shaped prime-power levels. No equivalence to Fermat primality or the degree-57 Moore problem is asserted.
