# The higher-prime packet normalizer forgets the square class

For the two [ramified packet models](gauss-jordan-ramified-packets-two-square-classes.md) A_u=(Z/p^r)[T]/(T^(p+1)−pu), with r≥2 and p≥5, the regular-unit normalizers are isomorphic as abstract groups. This complements the [ternary separation](shannon-jordan-packet-unit-and-normalizer-square-class-readout.md). The isomorphism does not identify the packet rings or the marked ramification scalar.

Set d=p+1. The normalizer is A_u^× ⋊ (E ⋊ <σ>), with σ(T)=−T and E the shears T↦T+w, w∈I=p^(r−1) T A_u. The scalar residue units split off as fixed factors. It suffices to compare U_1, the principal units, equivariantly for E and σ.

**Deep generators.** The logarithm identifies U_2 with M=T² O/T^(rd)O in the corresponding Eisenstein DVR: the convergence threshold is d/(p−1)<2. In the scalar basis 1,T,…,T^(d−1), the first two coefficients of M are multiples of p, with all others arbitrary modulo p^r. This additive description is independent of u. The sign sends T^j to (−1)^j T^j. On M a shear sends x(T) to x(T)+x'(T)w because w²=0. Here w has the fixed basis p^(r−1)T,…,p^(r−1)T^(d−1); all products with w depend only on reduction modulo p, where T^d=0. Thus the natural coefficient identification of M, and of E in that basis, preserves their actions and fixes the submodule pO/p^r O pointwise under E. It also preserves the sign action on E.

**One shallow generator.** Put h=(1+T)/(1−T). It generates U_1/U_2, and σ(h)=h⁻¹. Under the shear w, the ratio of its image to h has log 2w/(1−T²), again universal in the coefficient identification. The only remaining relation is the p-th power of h, which lies in U_2 with logarithm
```
L_u = 2p Σ_(j odd, j≥1) T^j/j.
```
This equality follows from the convergent logarithm on U_1 and agrees with the log isomorphism on U_2. Under coefficient identification the terms with j<d agree exactly (j=p is included without division by p after combining the scalar p). All terms with odd j≥d lie in p² O: writing j=kd+i, their coefficient valuation after using T^d=pu is 1+k−v_p(j). If p∤j then k≥1; if v_p(j)=1 then odd j≥d requires j≥3p and k≥2. For v_p(j)=v≥2, p^v≥(v+1)(p+1) for p≥5, giving k≥v+1. In particular L_u and L_v differ only by an element of p² O/p^r O that is negated by σ.

Choose K∈pO/p^r O with pK equal to this difference, which is possible since multiplication by p maps onto p² O/p^r O. It can be chosen sign-odd by taking (K−σK)/2. Compare the two groups by sending the first h to the second h times exp(K), with the sign of K chosen so their p-th power logs agree. Deep generators already correspond, and these are complete relations: U_1 is abelian, U_2 has index p, and h represents a generator of the quotient. The adjustment exp(K) is fixed by all shears, and its sign is inversion, so the comparison also respects the two actions. Extending across E and σ and across residue units proves the isomorphism.

The difference from p=3 is exact: depth two lies at the logarithmic threshold there, and one packet carries a cube root of unity. For p≥5 the deep module and shallow extension can both be matched, even though the two square classes remain distinct as marked algebras.
