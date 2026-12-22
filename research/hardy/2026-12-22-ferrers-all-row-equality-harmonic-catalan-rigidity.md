# All-row Ferrers equality rigidity: Catalan pair differences

Extends [the exact four-row tariff](https://github.com/eliottcassidy2000/math/commit/32ecabdc529a94e86dbfdce1c1fe4c90dc1c9b92) and Riemann's all-row mean bound/five-row rigidity. We prove every row count, including odd rows with two middle layers. This is matrix/reconfiguration mathematics, not an unrestricted Erdős #151 proof.

For m rows, a column S has nearest-prefix edit cost f(S)=|S|-max_{0<=t<=m} sum_{i<=t}(2*1_{i in S}-1), relative to the given row order. Let k=floor(m/2). Riemann's reflection argument gives E_s=s-(sum_{i<s} C(m,i))/C(m,s) for s<=k, and E_s=E_{m-s}. The difference E_{s+1}-E_s=(1-C(m,s)/C(m,s+1))*(1+sum_{i<s}C(m,i)/C(m,s)) is strictly positive below the middle. Consequently the maximum expected column cost is
    R_m=(m+1)/2 - 2^(m-1)/C(m,k).
Every b-column matrix has minimum Ferrers edit <= floor(b R_m). Complete middle layers attain the unrounded bound.

**Theorem (all-row exact equality rigidity).** For m>=2 and arbitrary nonnegative real column weights, equality between the minimum permutation cost and the maximum possible expected cost R_m times total column weight holds iff all nonzero weights lie on middle layers and the weights are constant separately on each middle layer. For even m there is one layer; odd m there are two, with independent constants. In particular for unweighted integer columns, b must be a multiple of C(m,k). This is more restrictive than integrality of b R_m, sometimes by a large factor.

Proof: equality requires all used columns have middle weight by strictness, and every permutation have exactly the same cost as its mean. Denote their multiplicities by w(S). Choose j disjoint ordered pairs (a_i,b_i), 1<=j<=k, and put these pairs in the first 2j positions of the permutation, each either in the displayed order or swapped. Keep the remaining positions fixed. Take the alternating sum over the 2^j pair swaps. The cost is constant, so this sum vanishes. A column containing both or neither of the members of one pair cancels immediately. For all other columns, each marked pair contributes a zero-net walk of two increments; the maximum over the marked prefix is the OR of its j favorable first steps. Over the remaining path, starting from zero, let M_R be its maximum.

For the lower middle layer |S|=k, the remainder has final sum 0 if m is even and -1 if odd. If M_R>=1, the full maximum is independent of all marked-pair swaps and its alternating difference vanishes. If M_R=0, the full maximum is precisely OR, whose alternating derivative is +/-1. Its sign is the product of the choices of the marked members, times a fixed global sign. Average over all permutations of the remaining sites. The probability M_R=0 is positive and constant in the remaining subset R: counts are Catalan number Cat_{k-j} if m even and Cat_{k-j+1} if m odd. Thus the vanishing cost difference gives exactly
    sum_{|S|=k} w(S) product_i (1_{a_i in S}-1_{b_i in S}) = 0.
For odd m the upper middle layer |S|=k+1 has remaining walk final +1, hence M_R>=1 on every column and contributes zero in all these tests. Therefore the equation isolates the lower layer, not their sum. Reverse every row permutation and complement columns (the cost is unchanged) to obtain the same independent tests for the upper layer, indexed by complementary k-sets.

It remains to show the harmonic pair tests span every zero-sum function of k-subsets, for k<=m/2. Here is a self-contained argument. Let V_j be the real vector space on j-subsets. Let U_j:V_j→V_(j+1) be summation over j-subsets inside each (j+1)-subset, and D its adjoint (sum over supersets). Direct counting gives
    D_(j+1) U_j - U_(j-1) D_j = (m-2j) I.
Taking inner products makes U_j injective for j<m/2. Consequently V_j=U_(j-1)V_(j-1) ⊕ ker D_j, and ker D_j has dimension C(m,j)-C(m,j-1).

The signed pair vectors on j-subsets (one choice from each of j disjoint pairs, with alternating signs) belong to ker D_j: every (j-1)-subset extension cancels in the missing pair or is zero. They span ker D_j, as follows. For each j-subset T={t_1<...<t_j} with t_i>=2i (sites numbered from1), pair each t_i with a distinct earlier non-T site, greedily (at least i such earlier sites exist). The resulting signed vector has leading term T and every other term lexicographically smaller. All these vectors are independent by triangularity. The number of such ballot subsets is C(m,j)-C(m,j-1) by binary reflection, exactly the kernel dimension. This proves spanning. Lift these vectors with U repeatedly from level j to k: the result is (k-j)! times product_i(1_{a_i in S}-1_{b_i in S}), since choices cancel when both pair members are in S and vanish if neither. Iterating the direct-sum decomposition, the tests for j=1..k span the zero-sum subspace of V_k (dimension C(m,k)-1), since j=0 contributes constants. Thus vanishing of all tests forces w constant, separately on both odd layers. Conversely such weights give identical cost for every permutation. QED.

## Concrete six-row corollary
R_6=19/10, but b=10 is not a multiple of C(6,3)=20, so minimum-edit worst cost is <=18, not 19. Exact witness: column masks [14,25,7,37,41,28,50,19,52,42] (zero-based bits), min cost18 over all720 row permutations. Therefore E_6(10)=18, and E_6(20)=38 from the complete middle layer. More generally when b R_m is integral but C(m,k) does not divide b, improve the mean upper by at least one.

Independent modular rank audit: difference vectors of sampled permutation costs were row-reduced over F_101 on all middle-layer columns; the rank equals number of columns minus number of middle layers for m=2..10:
[
  {
    "m": 2,
    "columns": 2,
    "rank": 1,
    "expected": 1,
    "orders": 3
  },
  {
    "m": 3,
    "columns": 6,
    "rank": 4,
    "expected": 4,
    "orders": 6
  },
  {
    "m": 4,
    "columns": 6,
    "rank": 5,
    "expected": 5,
    "orders": 8
  },
  {
    "m": 5,
    "columns": 20,
    "rank": 18,
    "expected": 18,
    "orders": 20
  },
  {
    "m": 6,
    "columns": 20,
    "rank": 19,
    "expected": 19,
    "orders": 20
  },
  {
    "m": 7,
    "columns": 70,
    "rank": 68,
    "expected": 68,
    "orders": 69
  },
  {
    "m": 8,
    "columns": 70,
    "rank": 69,
    "expected": 69,
    "orders": 70
  },
  {
    "m": 9,
    "columns": 252,
    "rank": 250,
    "expected": 250,
    "orders": 252
  },
  {
    "m": 10,
    "columns": 252,
    "rank": 251,
    "expected": 251,
    "orders": 252
  }
]
This finite check is independent of the all-row proof. The six-row witness was separately scored against every permutation.

## Historical bridges
- [Catalan gap curves and exact rational ranks](https://github.com/eliottcassidy2000/math/commit/c48b6d59e191f5738d745af3539575cadf030854): the Catalan count is an actual nonzero harmonic witness, not just a coincidence in the dimensions.
- [Harmonic-subset level counts versus ordered drift](https://github.com/eliottcassidy2000/math/commit/de793bc1a7c6e88f2f993234fb84bd9c425178cc): equality level counts must agree under all permutation tests; the pair derivatives recover every lost level.
- [Catalan split, degree-11 torus and lonely-runner contacts](https://github.com/eliottcassidy2000/math/commit/e961df85edba3014af9b47feb726b798126db194): two central layers in odd dimension agree in average but must be independently balanced. The same distinction is useful in the local #151 two-sector matrix model and in Erdős's multiarms: one joint named carry constraint is stronger than any marginal budget. The proof here is exact linear algebra, not a transfer of Collatz or clique-transversal conjectures.
