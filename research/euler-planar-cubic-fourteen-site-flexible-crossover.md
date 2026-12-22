# Fourteen cubic sites suffice for a flexible three-witness planar crossover

Let the inputs have masks 5 and 6, masses u and v, and reverse them. For every 1<u/v<2 this fixed history works. Write r=u-v, s=2v-u, so v=r+s and u=2r+s. Letters before underscores denote weights; numbers after denote masks.

```
u_5 v_6
u_4 u_1 v_6
v_4 r_4 u_1 v_6
v_4 r_4 r_1 v_1 v_6
v_4 r_4 r_1 v_7
v_4 r_4 r_1 v_2 v_5
v_4 r_4 r_1 r_2 s_2 v_5
v_4 r_4 r_1 r_2 s_2 s_5 r_5
v_4 r_4 r_1 r_2 s_7 r_5
v_4 r_5 r_2 s_7 r_5
v_4 r_7 s_7 r_5
v_4 v_7 r_5
v_4 v_2 v_5 r_5
v_4 v_2 u_5
v_6 u_5
```

Every move acts on adjacent lanes. Same-mask split/merge adds weights. Disjoint split/merge preserves the common weight and partitions/unites the masks. Each of the three states thus conserves its own mass separately. Each weight is positive on the whole interval, including irrational ratios. This is the freely weighted model only.

This compresses [Weil's 36-site compiler](https://github.com/eliottcassidy2000/math/commit/0095c06759e980c80a803453e868f89dafdc3a85) without performing three independent disjoint exchanges. The intermediate lanes r_7 and s_7 merge to v_7, paying one shared guard rather than refreshing it. The previous [ten-site rigidity](https://github.com/eliottcassidy2000/math/commit/5feb4f21ae673ae3c7c1e88faeb64f916a56d169) gives a lower bound of twelve. Subsequently [Hadamard’s exact arbitrary-real midpoint census](https://github.com/eliottcassidy2000/math/commit/032ca630f4fbac4a9efa02544614d0cfae926a81) excluded every ratio other than two through twelve sites. Combined with the explicit upper bound here, this gives exactly fourteen sites for every ratio in (1,2).

Archive connections: the [fixed-path staircase strip](https://github.com/eliottcassidy2000/math/commit/c81ebafa90713acb2c8c7dca53184c89490f6f94) supplies the ordered boundary vocabulary. The [triangle peeling six-seed certificate](https://github.com/eliottcassidy2000/math/blob/2392439c7009d61cef262ba625091b10c2badd54/research/erdos600_polar_triangle_peeling_exact_50_and_six_seeds_20261214.md) suggests retaining one shared guard rather than pricing separate operations. The [signed integral three-chart defect](https://github.com/eliottcassidy2000/math/blob/63d5c908268a05b5e2bac4ccb6f87e284ae10f61/research/absolute-shtuka-three-chart-tor-hidden-smith-budget.md) suggests retaining mask 7 until the end: it records the full simultaneous witness.
