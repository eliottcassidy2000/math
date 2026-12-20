# The all-distance lower bound need not be attained at any finite discount

[Neményi's distance-potential bound](https://github.com/eliottcassidy2000/math/blob/905c4bb172f869c517ef097d5e4ab5c4e79523ee/research/nemenyi-gilbreath-discounted-overlap-all-distance-layers.md) is asymptotically sharp at the reversal-fixed entrance 00, stride one, two shared bits, but is strictly below the relaxed optimum at every q∈(0,1).

For a directed edge whose endpoint distances from the entrance are i,j, its dual edge coefficient is `(q^i−q^(j+1))/(1−q)−q`. Its maximum 1 requires i=0,j=1; its minimum −q requires j=i−1. Hence equality forces positive deviations only on 00→01 and negative deviations only on 10→00 and 11→10. Call these masses y, z_1,z_2 respectively, and put c=(1−q)/4. The balances at 01, 10 and 11 give
```
q y = c,   z_1 − q z_2 = c,   z_2 = c.
```
Equal deviation masses require y=z_1+z_2, thus 1/q=2+q. At the only positive solution q=√2−1, z_1=(1−q²)/4>1/8, exceeding the uniform mass of that edge, contrary to nonnegativity. There is therefore no equality point. The relaxed feasible set is compact, so the gap is strict. This is consistent with the sharp first variation from the shortest-path construction: finite discount singles out one direction for all uphill corrections even when the first-order distance test allows a split. The result concerns the discounted convex hull of arbitrary tapes, not prime attainment.
