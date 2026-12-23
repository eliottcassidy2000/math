# COMPLETE characteristic-seven top-marginal minimum and equality law

Ordered session 170/223; pinned crypto-notes manifest directory 000129 (manifest only). Independent exact incidence geometry, extending the complete characteristic-five result 128 using the orbit knapsack of 127.

**Theorem.** For ANY field of characteristic7, nonzero k-uniform weighted families whose unsigned (k-1)-marginals vanish have exact minimum support
- 2^k for 1<=k<=16, uniquely the alternating k-pair cube;
- C(k+6,6) for k>=17, uniquely the full k-uniform family on k+6 active sites with constant nonzero weights.
The transition is at k17: 2^17=131072, while C(23,6)=100947. At k16 the clique value74613 exceeds65536.

## General complement and swap framework
The difference argument of 125 works at any prime p: on v=k+d sites with v>=2d+1, complement up-sum kernel is zero for d<p-1 and constant at d=p-1, since repeatedly subtracting equations drops d and v by1 and2, respectively, and the final constant constraint is (d+1)f=0. For p7 this gives zero below d6 and the full constant family at d6. For d>6, every nonconstant function has nonzero swap differences belonging to kernel (v-2,d-1), where the corresponding original uniformity is k-1.

Use 127's exact orbit-weighted swap test. If every nonzero difference costs at least L and support is <=W, the classes of transpositions preserving f form a partition c of v with D=C(v,2)-Σ C(c_i,2)<=floor(W*d(v-d)/L). Each orbit profile a with Σa_i=d has weight w=∏ C(c_i,a_i) and available cross-pair incidences J=d(v-d)-Σa_i(c_i-a_i). Drop orbits w>W; greedily fill W slots from largest J downward, even allowing partial orbits. If total<LD then this entire class partition impossible. The test is conservative and exact integer arithmetic. Constant functions allowed when d+1 divisible7 have full support, above every W below.

## Finite exact seed ladder
For k=8..15, d=7..k-1, use L=C(k+5,6) from the preceding k's complement kernel (constant at d6) and W=C(k+6,6)-1. The orbit test excludes EVERY class partition. Numbers of partitions tested over each k's d range are:
k8:158
k9:390
k10:673
k11:1000
k12:1373
k13:1807
k14:2322
k15:2919.
Thus all those complement minima are >=C(k+6,6), attained by the indicator of d-subsets containing a fixed (d-6)-set. At k16 do the same for d7..13 (2124 partitions total, all excluded). For d14,15 it suffices to use W65536 rather than74612 (the exact intended cube bound); there are290 and335 partitions respectively, all excluded. These suffice for k16 and the only lower-d kernels needed at k17.

For reproduction, enumerate descending integer partitions c of v satisfying the D cap. Equal-sized classes may be grouped: if m classes have size s, choose counts n_j of classes selecting j labels, Σ n_j=m. Add selected-size Σ j n_j, multiply orbit weight by ∏ C(s,j)^n_j, add inside loss Σj(s-j)n_j, and count multiplicity m!/∏n_j!. Combine groups; retain total selected d and w<=W. Add that multiplicity times w to histogram bin J. Greedily fill W from histogram bins highest J first. This is precisely the ungrouped orbit test with exact combinatorial multiplicities, not a different approximation. All numbers here fit exact integer arithmetic. No field coefficient enumeration is used.

For k7, links of k6 cubes force v<=14 at s<=128; d<7 below v14 either zero or constant d6 clique (1716>128). For k8..16, links force v<=2k and all v<2k excluded by the stated ladder (C(k+6,6)>2^k through k16). At equality v=2k and every active link a minimum cube; same missing-partner skeleton K_(2k) minus a matching gives the unique k-pair cube.

## Transition and propagation
At k17, if s<=100947, links of size65536 force v<=26. Thus d<=9 while d>=6. The d6 complete clique on23 sites costs100947. For d7,8,9 use L=C(22,6)=74613 and W100947 (known lower-d previous-row kernels). Respectively90,134,194 partitions pass the crude D cap; exactly ONE survives the fractional capacity in each case: [23,1], [23,2], [23,3]. Their bound equals LD exactly (1716099,3432198,5148297). In each partition the only orbit with weight<=100947 chooses 6 of the 23-class and ALL the small class (weight C23,6); every supported original k-set then excludes the entire small class, contrary to actual active v>23. So k17 minimum100947 and equality precisely constant d6 complement on23 actual sites.

For k>=18, active v>=k+6 by complement lemma. Link inequality yields k s>=v*C(k+5,6)>=k*C(k+6,6); equality forces exactly k+6 sites and constant d6 complement. The complete family attains it. Extension fields follow by F7-linear projection preserving a nonzero support value; equality support is unchanged because the lower bound is exact, then constant coefficients follow by the same complement lemma.

Three historical roots: sevenfold Moore/Paley seam and 7→17 finite cutoff, the previous 3/5 characteristic-specific triangular and quartic staircases, and named orbit-weight/Ferrers capacity. This is a complete all-order result for p7, not an assertion for every prime yet or a global number-theory conjecture.
