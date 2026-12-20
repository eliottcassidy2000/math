# Two independently moving endpoints cannot share an optimal reset

[Cauchy's one-end theorem](https://github.com/eliottcassidy2000/math/blob/aa61c190cef2fe9714f9f0cb22edcb6eb178f25d/research/cauchy-gilbreath-edge-memory-exact-no-wall.md) gives a best span ceil(M/2^t) when just one endpoint of an integer cone varies in [0,M]. Let **both** endpoints vary independently over that range, with the intervening cells fixed. The minimum possible apex span over choices of those intervening cells is
```
depth 1: M
depth 2: ceil(M/2)
depth 3: ceil(M/3)
depth 4: ceil(M/6).
```
Over a real interval omit the ceilings. In particular the depth-three or depth-four bounds cannot be obtained by optimizing both one-sided folds independently.

At the final update the two parents read the two moving endpoints separately. Each possible parent set is a full interval: a fold x↦|x−b| maps a real interval or an interval of consecutive integers to another such interval. For t=1 this is direct. For t=2 a common interior a gives both parent ranges [0,max(a,M−a)], yielding the stated optimum.

At depth three write the two middle entries as a,b, d=|a−b|, and R_i=max(i,M−i) for i=a,b. The two parent intervals are [0,max(d,R_a−d)] and [0,max(d,R_b−d)] because d≤R_a,R_b. Thus the apex span is K=max(d,R−d), R=max(R_a,R_b). The two middle entries are at distance d, giving R≥(M+d)/2, so K≥M/3. For integers take d=ceil(M/3), choose a=floor((M−d)/2), and set b=a+d. This attains the bound. Over reals use a=M/3,b=2M/3.

For depth four let a,b,c be the three interior entries, d_1=|a−b|, d_2=|c−b|, and L_1=max(d_1,R_a−d_1), L_2=max(d_2,R_c−d_2). Before the third exterior fold the parent ranges are [0,L_1] and [0,L_2]. Put g=|d_1−d_2|. We always have g≤max(L_1,L_2). If g exceeds the smaller L_i, that parent's range after its fold is [g−L_i,g]. The other parent range has left endpoint zero, and contains g, so the final apex span is at least g>L_i≥M/4. Otherwise both folded ranges start at zero, and the final span is at least half of max(L_1,L_2). The two endpoint neighborhoods need not share the same d, but their own central R arguments yield R_a+R_c≥M+|a−c|≥M+g. If K is the final span, then g≤K and L_i≤g+K. Now max(d_1,d_2)≤g+K and min(d_1,d_2)=max(d_1,d_2)−g. Therefore
```
M+g ≤ R_a+R_c ≤ L_1+L_2+d_1+d_2 ≤ 3g+4K ≤ g+6K.
```
This forces K≥M/6. For the real attaining triple use (M/3,2M/3,M/2), giving d_1=M/3,d_2=M/6 and L_1=L_2=M/3. For integers M≥2 set C=ceil(M/6), a=floor((M−2C)/2), b=a+2C, c=a+C. Then d_1=2C,d_2=C,g=C, R_a≤4C and R_c≤3C, so C≤L_i≤2C and the final span is at most C. M=1 follows from parity and the range [0,1].

Three archive lenses: [first-hit cones](https://github.com/eliottcassidy2000/math/commit/0feb088178100a566766539ab948341f1fdef536) are why each parent has only one moving endpoint; [one marked perspective](https://github.com/eliottcassidy2000/math/commit/4a4913a5531c24b8aa9029a97034142a98e39cfb) distinguishes knowing both edge ranges from knowing their overlap; [coherence versus cost](https://github.com/eliottcassidy2000/math/commit/9f052ff5326c397f2ad4acab752b682d805f5923) records why independently cheapest folds need not coexist on a shared middle row. This is a synthetic boundary theorem, not an actual-prime reset claim.
