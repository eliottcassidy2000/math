# Exact signed norm lengths for cyclic genera and four target orbits

The [synchronized index theorem](https://github.com/eliottcassidy2000/absolute-shtuka/commit/6eed693885f7077380eac90dfed0e871153298b4) reduces the avoidance exponent to k(S): the minimum number of terms in a signed word whose signed sums cover all requested ideal classes. A length k corresponds to an ambient index asymptotic to y^(2k). Here are two exact evaluations of that finite optimization, assuming the class group and target set are fixed.

## Full cyclic genus

In a cyclic group A=C_h of odd order h, the full group has k=ceil(log₂ h). Cardinality gives the lower bound. Take g_i=2^i for i=0,…,k−1: the signed sums are an arithmetic progression of length 2^k and step two, hence cover A.

For h=2m with m>=2, write k_0=ceil(log₂ m). The full **odd** genus has k=k_0. The full **even** genus also has k=k_0 unless m is a power of two, in which case its exact length is k_0+1. To verify this:
- The same powers-of-two word covers the odd genus in k_0 terms.
- If m is not a power of two, replace the largest term L=2^(k_0−1) by L−1. The resulting subset sums cover [0,2L−2] since its two underlying intervals meet at L−1. There are 2^k_0−1>=m consecutive subset sums, and the total of the word is even. Therefore its signed sums cover the even genus.
- If m=2^a, a length-a word covering a genus must have each subset sum mod m exactly once. For each j=1,…,a, evaluating its subset-sum generating product at a primitive 2^j root of unity gives zero. Thus some g_i is 2^(j−1) mod 2^j. These a requirements need a distinct term each, including exactly one odd term. The total is odd, so this length cannot give the even genus. Add one odd term to an optimal odd word to cover the even genus in a+1 reads.

## Four inverse-orbits inside one genus

Ignore the sign of each target class because every signed cube is symmetric. Three distinct inverse-orbits in one genus need exactly three terms (cardinality of the inverse-orbits gives the lower bound and the signed norm construction gives the upper bound). Four distinct inverse-orbits in one genus need exactly three terms **iff** representatives a,b,c,d can be chosen with a=b+c+d; otherwise they need four. In a three-term cube the four inverse-orbits of the all-positive and the three one-flip choices necessarily have that identity. Conversely choose half-classes satisfying 2g_1=a−b, 2g_2=a−c, 2g_3=a−d. The relation implies 2(Σg_i−a)=0. Adjust one g_i by that two-torsion discrepancy, preserving its double, and the four target signs are realized.

For a concrete class-group example, discriminant −167 has 11 reduced forms (one principal and five inverse pairs), so its class group is cyclic of order 11. The four inverse-orbits represented by 0,1,2,4 in generator coordinates have no signed relation: ±1±2±4 is odd, nonzero, and has magnitude at most seven, hence cannot vanish mod 11. The four charts therefore cost ambient index asymptotic to y^8 even though they agree by genus. The full eleven-class problem also costs y^8. By contrast a compatible four-orbit set represented by 0,1,2,3 satisfies the relation and costs y^6. Thus merely counting the target classes does not determine the common-index exponent.

This prices equal determinants of independent integral comparison maps. It does not align those maps, identify a Lean-selected chart, or resolve absolute gluing.
