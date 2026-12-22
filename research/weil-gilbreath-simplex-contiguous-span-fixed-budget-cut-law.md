# Exact fixed contiguous-span budgets for every integer overlap simplex

Extend [Erdos's one-unit full prime simplex and interval theorem](https://github.com/eliottcassidy2000/math/blob/45953a903d93000fd346304cdfe2baa6b5bdb01f/research/erdos-gilbreath-actual-three-gap-full-simplex-and-interval-budget.md) to arbitrary total C in the [periodic overlap fiber](https://github.com/eliottcassidy2000/math/blob/0877ff6ff50eb5d0ff0ffc6643d92f8ce2df2065/research/weil-gilbreath-periodic-overlap-simplex-and-parity-extinction.md). Query exact contiguous spans, not individual gap phases only. Every span, after removing its fixed baseline and its complete periods of length K, reads the sum of w on a cyclic interval, where w>=0 is integral and sum w=C. Every cyclic interval can be read, using its complement if necessary inside one period.

For K>=2, C>=1, the minimum number of fixed noiseless contiguous-span queries recovering every point is

    K - max(1,floor(K/(C+1))).

In particular C=1 gives ceil(K/2), C=2 gives ceil(2K/3) when K>=3, and C>=K-1 gives K-1. No assumption that every point occurs at actual primes is made.

## 1. Exact distance for any fixed bank, including wrong answers and erasures

Name the K boundary positions around the circle, with physical cycle edges corresponding to the K coordinates of w. A query for a cyclic interval is an edge on these boundary positions; its reply is a difference of two prefix potentials after accounting for the known total C. Let G be the query multigraph (parallel queries counted as distinct if permitted). For a nonempty proper subset S of boundaries let c(S) be the number of runs of S along the physical circle, i.e. half the number of cycle edges crossing the cut. The **exact Hamming distance** between two distinct reply vectors, counting zero if some distinct inputs give identical replies, is

    d_min(G;C) = min_(S nonempty proper, c(S)<=C) |delta_G(S)|.

Proof: for two tapes w,w', their difference a=w-w' has integer entries, sum zero and positive mass at most C. It is a cyclic discrete gradient a_i=H_(i+1)-H_i of integer boundary potentials H (unique up to a constant). The query replies differ exactly on edges with unequal endpoint H. If the tapes differ, take a nontrivial integer level set S of H. Every edge in its query cut has differing replies. Each level-set physical cut has c(S)<=sum a_i^+<=C, by discrete coarea (or directly because every level crossing costs at least one). This proves the lower bound. Conversely take H=1_S for a minimizing cut. Its gradient has positive and negative mass c(S); take w=a_++v and w'=a_-+v with any common nonnegative integer vector v of mass C-c(S). Both are valid tapes and exactly that query cut differs. Thus the distance is attained, not merely bounded.

In particular 2e+s<d_min is necessary and sufficient for unique recovery from e arbitrary wrong numeric replies and s marked erasures. This is a restricted-cut criterion: the cyclic run limit comes from the total mass, not from unrestricted prefix potentials. With C>=floor(K/2) all nontrivial cuts qualify; in that regime the condition becomes ordinary edge connectivity. The model has known C and no extra actual-prime promise.

## 2. Optimize the noiseless bank exactly

Contract each connected component of G to a vertex, keeping every physical-cycle edge with multiplicity. Let b be the number of components. If b>=2, the criterion implies that every nontrivial cut of this quotient physical multigraph crosses at least 2(C+1) edges. In particular each component must contain at least C+1 original boundary positions: each position can contribute only two edges to its cut. Therefore b<=floor(K/(C+1)). A bank with b components needs at least K-b query edges. If b=1 the standard connected-graph bound requires K-1. These give the asserted lower bound including the extremal large-C case.

For the construction let b=max(1,floor(K/(C+1))). If b=1, connect all boundary positions by a spanning tree of interval endpoints. Otherwise label the first b(C+1) physical boundary positions by (0,1,...,b-1) repeated C+1 times. Assign every remaining position the final label b-1. The quotient physical cycle contains C+1 copies of the b-cycle (for b=2 each copy consists of two parallel edges); extra repeated positions merely add loops. Its edge connectivity is at least 2(C+1), since a nontrivial cut crosses each copy at least twice. Turn each label class into one connected query component by choosing a spanning tree of its occurrences: every edge between two named boundary positions is a legal contiguous interval query (possibly use complement). This uses exactly K-b distinct queries. The construction and lower bound match for all K,C.

For C=0 the fiber has one state and needs no reads; K=1 also needs none.

## 3. A capped actual-prime fixture

Euclid's [nonbinary raw-height price](https://github.com/eliottcassidy2000/math/blob/34d812f1d720b093db24d15a6b3bc3420d94bb5d/research/euclid-gilbreath-nonbinary-zoom-sharp-raw-cap.md) prompts imposing an independent raw cap H on the simplex. In the preceding fiber notation, the extra constraint on each w_j is

    w_j <= u_j = c_j + floor((H-max_(i congruent j mod K) g_i)/q).

An upper cap can therefore be incorporated exactly (not guessed from the apex): if any u_j<0 the feasible fiber is empty, otherwise its count is coefficient T^C of product_(j<K)(1+T+...+T^u_j). This is an inclusion-exclusion bounded-composition formula. For the K=4, C=2 actual fixture of the earlier theorem, raw cap H=9 leaves six of the ten points; the mod-7 guard removes one, so five remain. All three observed prime windows satisfy H=9; after this cap and guard the apex is 2 precisely at w=2000, and 0 at every other retained point. One raw coordinate w_0 distinguishes them, so the apex budget drops from the uncapped wheel promise's two adaptive/three fixed to one either way. This concerns a known independent cap, not a proved uniform bound on primes. The all-simplex recovery theorem does not transfer its lower bound unchanged to a capped or prime-restricted fiber.

## Finite all-bank replay

For K=2,...,6 and C=1,...,4, enumerate all distinct fixed interval banks as simple graphs, test the exact cut criterion, and check the predicted minimum:

```js
for(let K=2;K<=6;K++){
 let E=[];for(let i=0;i<K;i++)for(let j=i+1;j<K;j++)E.push([i,j]);
 let cuts=[];for(let s=1;s<(1<<K)-1;s++){
  let k=0;for(let i=0;i<K;i++)k+=((s>>i)&1)^((s>>((i+1)%K))&1);
  let m=0;for(let i=0;i<E.length;i++)if(((s>>E[i][0])&1)!=((s>>E[i][1])&1))m|=1<<i;
  cuts.push([k/2,m]);
 }
 for(let C=1;C<=4;C++){
  let best=99;
  for(let M=0;M<1<<E.length;M++){
   let n=0;for(let x=M;x;x&=x-1)n++;
   if(n>=best)continue;
   if(cuts.every(([c,m])=>c>C||Boolean(M&m)))best=n;
  }
  if(best!=K-Math.max(1,Math.floor(K/(C+1))))throw Error([K,C,best]);
 }
}
```

## Three archive transfers

* [S208 native metagraph tree physics](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/session208/native-tree-physics/PROOF.md): total variation is transported by cuts even when quadratic energy is not. Here coarea on the physical cycle translates the exact C-unit budget into allowable cuts.
* [Petersen circulation-bank hidden scales](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/research/petersen_cycle_bank_hidden_scales_20261216.md): contraction changes the correct cycle/cut carrier; here query-component contraction leaves the physical multigraph with its edge multiplicities.
* [Staggered Gilbreath loss endpoint graph](https://github.com/eliottcassidy2000/math/blob/1a7838051810b4d823b07dfc654159dd9b56ae9e/research/gilbreath-staggered-loss-endpoint-graph.md): a query edge measures a potential difference. The new ingredient is the restriction to physical cuts with at most C runs, and the optimal bank resulting from that restriction.

Next: adaptive optimum for C>1 and exact noisy fixed-bank optimization for restricted cuts. None of these readout statements supplies the missing uniform prime estimates.
