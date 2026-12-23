# COMPLETE characteristic-thirteen top-marginal law via a two-shore capacity filter

Ordered session 173/223; pinned crypto-notes manifest directory 000132 (manifest only). Independent modular hypergraph algebra extending 131's p11 theorem.

**Theorem.** In characteristic13, minimum nonzero support under unsigned top-marginal zero is 2^k through k36 (unique alternating cube), then C(k+12,12) at every k>=37 (unique constant complete k-block on k+12 active sites). At the transition C(49,12)=92,263,734,836 < 2^37; at this first rung the active-site link bound alone forces at most49 sites. Thus equality classification at the transition needs no residual kernel enumeration.

## New independent two-shore capacity filter
In complement d-subset coordinates on v=k+d sites, let every nonzero swap difference cost >=L, and suppose support <=W. For each symmetry class C of size c, every pair between C and its complement has nonzero difference, hence requires at least c(v-c)L total available incidence. A d-set choosing x labels from C has at most
J_C(x)=x(v-c-d+x)+(c-x)(d-x)
such comparisons. There are C(c,x)C(v-c,d-x) possible sets with that x. Since f is invariant under permutations within C, a nonzero such orbit has at least C(c,x) entries, so delete x with C(c,x)>W. Now greedily fill W slots from remaining x in decreasing J_C(x), allowing partial orbits and ignoring all other constraints. If the total is <c(v-c)L, that class size c is IMPOSSIBLE in any symmetry partition of f. This is a necessary bound independently of every other class, hence can be applied before listing partitions. Combine with minimum-class size c>=ceil(v-Wk/L) and global D cap from 131, then the full orbit-profile knapsack of 127. This dramatically reduces computation without discarding any feasible trade.

## Exact finite bridge
For d<12 complement kernel zero, at d12 constant. For k=14..36, d=13..k-1, use L=C(k+11,12), W=C(k+12,12)-1 inductively. The exact audit of all partitions surviving the two-shore filter gives the following numbers (before full orbit knapsack / after full knapsack):
k14,15,16: 0/0 each;
17 13/3; 18 29/1; 19 25/4; 20 22/5; 21 21/8; 22 20/9;
23 19/6; 24 19/6; 25 20/7; 26 20/5; 27 18/5; 28 22/5;
29 24/7; 30 26/5; 31 26/4; 32 26/3; 33 29/4; 34 30/4;
35 32/5; 36 33/4.
Total 474 partitions tested, 100 residual systems. Every residual compressed up-sum matrix has nullity ZERO over F13 when orbit coordinates of weight>W are removed. Verified also in a second replay using exact Pascal integer binomials and saturating products/histogram counts at W+1 (all objective comparisons then fit exact integer arithmetic). Reproduction: use the explicit independent cut table J_C above for every possible c; enumerate surviving descending partitions with D cap, apply grouped profile histogram as in 129, then create one variable per allowed d-profile and equation Σ b_i f(b-e_i)=0 per (d+1)-profile as in 126.

Thus every indicated complement kernel has min C(k+12,12), attained by a fixed (d-12)-subset extension family. For k<=12 cube law by large characteristic; k13 complement d12 constant is already too expensive. For k14..36 link induction forces any support<=2^k to have v<=2k; all v<2k cost at least C(k+12,12)>2^k by this ladder. Equality at v2k makes every link a minimum cube, forcing the paired skeleton and signs.

## Transition
At k37 use previous min2^36; if s<=C49,12, link bound gives v<=floor(37*C49,12/2^36)=49. Active-site complement lemma needs v>=k+12=49. Hence exactly49 active sites, d12 constant, no other support is possible. Link counting propagates the exact complete-block minimum and equality forever. Extension fields follow by F13-linear projection preserving a nonzero entry, then the equality support and constant/alternating signs are forced.

Three roots: prior 13/19 marked seam numerology now linked to actual symmetry class incidence; two-shore Ferrers/Hall capacities; and the characteristic-specific simplex/cube geometry. This extends the exact first six prime characteristics (2,3,5,7,11,13), not all primes yet.
