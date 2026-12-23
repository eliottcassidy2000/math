# COMPLETE characteristic-eleven top-marginal minimum at every order

Ordered session 172/223; pinned crypto-notes manifest directory 000131 (manifest only). Independent modular incidence result. Extends the complete prime 5 and7 laws of 128–129 and Fermat's universal eventual-complete-block theorem.

**Theorem.** In characteristic11, the minimum support of a nonzero k-uniform unsigned top-marginal trade is 2^k through k29, uniquely an alternating k-pair cube, and C(k+10,10) for every k>=30, uniquely a constant-weight full k-uniform family on k+10 active sites. At k30 the exact minimum is847,660,528 (<2^30). Thus the candidate entropy crossing is attained here, not merely bounded by a later rung.

## New symmetry-class size filter
Use the complement swap test of 127 with d-subsets of v=k+d sites, d<k, and nonzero swap difference minimum L. Suppose f has support<=W and is constant on symmetry class swaps. For any one class C of size c, all c(v-c) cross pairs have nonzero swap differences. Every supported d-set contributes to at most c*k such comparisons (each selected or unselected class vertex can see at most k opposite-membership external vertices, since k>=d). Therefore
c(v-c)L <= W c k, or c >= ceil(v-Wk/L).
At W=C(k+p-1,p-1)-1 and L=C(k+p-2,p-1), this forces c>=d-p+2. This inexpensive exact filter greatly reduces the partition list at large d. All other steps are the grouped orbit-weight fractional knapsack (129). Where it does not exclude a partition, use the compressed up-sum matrix of 126 over F_p, retaining only coordinates whose orbit weights fit W.

## Complement ladder for p11
For d<10, zero complement kernel; at d10, only constants. For k=12..29 and d=11..k-1 use L=C(k+9,10) from the preceding k, W=C(k+10,10)-1. Exclude constant functions (full support>W). The orbit algorithm, including the class-size filter above, proves all these kernels have minimum >=C(k+10,10). Sharpness follows by choosing all d-sets containing a fixed (d-10)-set, since each containing (d+1)-set then has exactly11 extensions.

Exact partition counts aggregated by k (before knapsack / after knapsack):
12:252/0; 13:438/0; 14:566/1; 15:668/4; 16:732/3; 17:754/1;
18:782/0; 19:803/0; 20:763/3; 21:758/4; 22:762/4; 23:769/4;
24:776/4; 25:789/4; 26:780/5; 27:769/5; 28:744/5; 29:707/6.
Every surviving partition has TWO classes and compressed kernel dimension0 after discarding heavy coordinates. For example k14,d13 leaves [18,9] with six retained coordinates, rank6. Thus no field weight enumeration at all was necessary. Reproduction: enumerate integer partitions with all c above the class-size bound and D cap, aggregate equal-size profile groups as in 129, then check the remaining two-class compressed matrices with row b coefficient b_i at column b-e_i modulo11. All weights may be capped at W+1 during multiplication and histogram addition, preserving the exact comparisons.

For k<=10 use p>k; at k11 the complement d10 full block already exceeds2^11. Induct with the above ladder to k29: support<=2^k gives v<=2k; every smaller v costs >=C(k+10,10)>2^k. Equality at v=2k forces all links alternating cubes, hence the global paired matching skeleton and alternating coefficients.

## Transition k30 and all later k
With W=C40,10=847660528 and previous min2^29, link counting yields v<=47; possible complements d10..17. At d10, constant block achieves W. For d11..17 take L=C39,10, W inclusive. Crude filtered partition counts are 435,179,110,82,67,57,50 respectively. Exactly ONE survives knapsack at each d: [40,d-10]. Its only retained orbit takes ten labels from the size40 class and all small-class labels, with weight W; this means the original support excludes the whole small class, contrary to actual v>40. Thus only the constant full block at v40 remains.

For k>=31 all active sites number >=k+10 by complement lemma. Link counting gives k s>=(k+10)C(k+9,10)=k C(k+10,10); equality forces the constant complement block on k+10 sites. This propagates forever. For arbitrary characteristic11 extension fields, project the finite coefficient span to F11 preserving a nonzero value; equality supports cannot shrink below the already certified minimum and coefficients force the same constant or alternating structure.

Three roots: the prime11/level11 newform arithmetic theme, characteristic-dependent Pascal/simplex versus cube erasure, and named orbit stabilization in the tournament/Smith dictionary. This fully closes p11, not just the finite endpoint; all-prime middle windows remain a broader problem.
