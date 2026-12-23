# Five-symbol signed subset reads: exact six-clock budget

Following the [four-symbol exact noisy scalar bank](https://github.com/eliottcassidy2000/math/commit/918d3f37b297c0ad11c84271340d3cfba0770b5c), take signed measures of fixed known total on five named symbols. A physical read returns the sum on any subset; repetitions count. Require scalar Hamming distance at least D between any two distinct records. Equivalently every nonzero zero-total vector must give at least D nonzero readings. Work over the reals or integers; because the tests have integer coefficients, the minimum distance is identical.

**Exact minimum:** write D=6t+r, 0<=r<6, D>=1. Then
    m(D)=10t + b_r,     b=(0,3,4,7,8,9),
except m(1)=4 and m(2)=5. First twelve costs are 4,5,7,8,9,10,13,14,17,18,19,20. The same minimum holds for any sharp forest carrier's individual five-symbol zero-total marginal register. Independent registers add their costs when queries may read only one register at a time. No general #151 or coding-complexity separation is claimed.

## 1. Exactly 45 essential directions, in three orbits

Complementary subset queries are equivalent on a zero-total difference, so only five singleton and ten unordered pair cuts matter. Let their multiplicities be s_i and w_ij.

Every nonzero zero-total vector has a nonzero-cut support containing the support of one of the following directions, up to nonzero scaling and permutation:
    A = (1,-1,0,0,0),       10 distinct supports;
    B = (1,1,-1,-1,0),      15;
    C = (1,2,-1,-1,-1),     20.
Proof by number of nonzero coordinates. With two it is A. With three there cannot be an opposite-valued pair of nonzero entries, so replacing by a transfer between any two nonzero positions only increases the zero-cut set. With four, an opposite pair forces the complementary pair to be opposite too. If the two absolute values are equal one obtains B; otherwise choose B with the same opposite-pair signs, adding zero pair cuts. If there were no opposite pair, any B on the same support also works. With five nonzero entries the graph of opposite pairs is bipartite and has no two disjoint edges (their four values would cancel, forcing the fifth zero). It is therefore a star with at most three edges, since four opposite values to the center would have nonzero sum. Extend that star to three opposite edges, giving C. Thus the 45 directions suffice for every nonnegative multiplicity vector. The three orbits are also individually minimal: A has support two and pair zeros complementary to its transfer; B has one zero symbol and four opposite edges; C has three opposite edges on five nonzero symbols and neither A nor B can reproduce those edges and all its zero singleton tests. Directly they have respectively 6,6,7 nonzero pair cuts. In particular the ten pair cuts once each give distance 6. The 45 support masks were independently obtained as null vectors of triples of independent query rows in four-dimensional zero-total space.

## 2. The lower bound reduces to a tiny periodic defect

Let m=sum s_i+sum w_ij, S=sum s_i, and let t_i=s_i+sum_{j!=i}w_ij, T=sum t_i=2m-S. The ten A transfer distances are
    t_i+t_j-2w_ij = D+e_ij,  e_ij>=0.
Summing gives E=sum e_ij=6m-2S-10D. In particular m>=ceil(5D/3). Write E_i=sum_{j!=i}e_ij. Summing incident transfers gives the exact decoding
    t_i=4D-T+E_i-2s_i;
    w_ij=(t_i+t_j-D-e_ij)/2.
Thus e_ij mod2 = D+E_i+E_j mod2. An even number of the five E_i are odd; put p_i=E_i mod2. If D is even, minimal parity-support sizes for |p|=0,2,4 are 0,6,4; if D is odd they are 10,4,6. This is the complete parity fence on K5. In particular when D=6t+1 or 6t+3 the lower bound m=ceil(5D/3) gives E<=2 or E=0, impossible. When D=6t+4 at m=10t+7, E=2-2S and p=0. Up to renaming there are only two possibilities:
- S=0 and e_01=2: residual pair weights (after subtracting uniform t) are 1 on every pair meeting {0,1}, zero elsewhere. B=(1,1,0,-1,-1) reads only 3 residual cuts.
- S=1 and e=0: singleton 0 has weight 1, residual pairs avoiding 0 have weight 1, all others 0. B=(0,1,1,-1,-1) reads only 2 residual cuts.
Both yield distance <6t+4.

At D=6t+3 the next attempt m=10t+6 has E=6-2S. The parity fence leaves only |p|=2,S=0 (one extra double edge above parity), |p|=2,S=1 (no extra), or |p|=4,S=0 (no extra). Each is excluded by B. Here is the complete finite residual check up to renaming p, with the last column minimum B-read count across the 15 directions. All residual pair multiplicities are allowed to be negative for this check, which only strengthens the exclusion for large t.
    |p| S  residual configurations  minimum residual B distance
     2   0          10                     2 in all
     2   1           5                     1 in all
     4   0           1                     2
Every B has exactly six nonzero pair cuts, hence add 6t to these distances, still short of 6t+3. No other m below the claimed formula survives the basic bound. For D1 and D2 use the four-dimensional Singleton bound m>=D+3: after removing D-1 coordinates the read map must retain rank four.

The small table can be reproduced with this complete integer pseudocode (indices 0..4):
    for p in ([1,1,0,0,0],[1,1,1,1,0]):
      for S in (0,1):
        B0[ij] = (3+p[i]+p[j]) % 2
        E=6-2*S
        if sum(B0)>E: continue
        enumerate e=B0 + 2*unit_edge if E-sum(B0)==2 else e=B0
        enumerate singleton weights s with sum S
        T=12-S
        t_i=12-T+sum_j e_ij-2*s_i
        w_ij=(t_i+t_j-3-e_ij)/2
        read all 15 B directions; output minimum
The residual distributions shown are exhaustive. The translation by t in all pair weights is exact in the reconstruction, so this finite calculation proves the infinite lower bound.

## 3. Matching banks for all D

Read only the ten pair cuts; table columns are 01,02,03,04,12,13,14,23,24,34. Every row below has verified minimum distance at least its stated value on all 45 directions.
    D | weights
    1 | 0 1 0 0 0 1 0 0 1 1
    2 | 1 1 0 0 0 1 0 0 1 1
    3 | 0 0 1 1 0 1 1 1 1 1
    4 | 1 0 1 1 0 1 1 1 1 1
    5 | 0 1 1 1 1 1 1 1 1 1
    6 | 1 1 1 1 1 1 1 1 1 1
    7 | 1 1 1 2 1 1 2 0 2 2
    8 | 1 1 1 2 1 1 2 1 2 2
For every increase of six in D add one to all ten pair weights; every directed test gains at least six. Thus the first six r classes and the special improved D7,D8 bases cover every positive D. An independent search through D18 generated all permissible parity profiles and excess/singleton allocations at each candidate budget, reconstructed the read multisets, and agreed with the formula.

## 4. Three historical mechanisms and scope

- [July S71 minimal tournament cut code until it isn't](https://github.com/eliottcassidy2000/math/blob/acbcc4c133c020dcb0efb87e625fa109b5684fb9/07-reflections/the-minimal-code-is-a-cut-until-it-isnt.md): separating pair endpoints gives an average lower bound, but a structured cut menu may collide on denser states. Here the 2+2 cancellation creates specific six-clock surcharges beyond the pair count, not a tournament isomorphism count.
- [October tetrahedral pair-midpoint exact refinement](https://github.com/eliottcassidy2000/math/blob/acbcc4c133c020dcb0efb87e625fa109b5684fb9/04-computation/experiments/tetrahedral_pair_refinement_20261004.py): the three Klein matching cuts on four labels are the old four-symbol obstruction. Adding the fifth label gives 15 balanced-four cancellation directions and 20 star directions, genuinely new rather than a repeated tetrahedral menu.
- [Pollock growing-shore five-slot Ferrers safety](https://github.com/eliottcassidy2000/math/blob/acbcc4c133c020dcb0efb87e625fa109b5684fb9/research/pollock-ferrers-growing-shore-five-cycle-safe-limit.md): exact five-slot compatibility depends on a matching register, not aggregate layer sizes. Here the excess odd-degree register on K5 and opposite-pair matching obstruction are separate costs; neither predicts Pollock representations.
- Live four-symbol peer bank and the [all-block forest marginal algebra](https://github.com/eliottcassidy2000/math/commit/1d8d8eb397758978ab4ec2fdb2fa47aac7b36988) make the latter read tariff additive across independently realizable zero-total marginal registers. The finite scalar oracle differs from full joint-table faults and from the physical word metric. Higher q remains a separate combinatorial coding problem.
