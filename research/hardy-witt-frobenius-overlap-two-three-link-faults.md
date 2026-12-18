# Sharp Frobenius overlap networks for two and three link faults

The [vertex-erasure frontier](https://github.com/eliottcassidy2000/abstract-structures/blob/0581cb704fbf5cca2b38aea003d1ee95db84827e/abstract-concepts/witt-aligned-frobenius-vertex-erasure-link-fault-frontier.md) settles zero or one lost link for degrees 6,10,15. The next two points are sharp:

| known missing slots allowed | link-fault budget t | fewest slots | fewest links at that slot count |
|---|---:|---:|---:|
| none | 2 | 4 | 5 |
| none | 3 | 5 | 6 |
| s≥1, k=s+1 | 2 | 3k | ceiling(9k/2) |
| s≥1, k=s+1 | 3 | 3k | 6k |

Here t counts erased links plus twice the number of wrong link tables, under the [exact cut criterion](https://github.com/eliottcassidy2000/math/blob/d5ed33074eec8b4869af6bc645ccbd9cc63e42b7/research/weil-witt-aligned-frobenius-cycle-overlaps-exact-distance.md). The result is for simple overlap graphs and all source sizes. Recovery is of cycle *types* and not a coherent generator.

## Lower bounds and packing into blocks

Each of the degrees must have at least k copies, or one type can be erased en masse. At exactly 3k vertices retain a chosen vertex and erase the other k−1 of its type. If its original cross-type degree is ≤t, erase its remaining incident links: after isolation no component contains all three types. Thus each original vertex needs at least t+1 cross-type neighbors and the handshaking lemma gives ceiling(3k(t+1)/2). In particular same-type links cannot help meet this degree floor.

For the upper bound use disjoint blocks with m=2 or m=3 slots per type, and require each block to tolerate m−1 vertex erasures plus the full t link faults. Any k≥2 is a sum of twos and at most one three. With k−1 vertex erasures, some block has at most m−1 erased vertices; otherwise every block would spend its entire m and the total would be at least k. This block alone recovers. The floor ceiling(9k/2) is additive under this decomposition, as is 6k.

The four exact base blocks follow. Vertices are indexed with contiguous A,B,C blocks, where A=6, B=10, C=15.

```js
const a2=[[0,3],[1,2],[1,3],[0,4],[0,5],[1,5],[2,4],[2,5],[3,4]];
const a3=[[0,5],[1,3],[2,3],[2,4],[0,7],[0,8],[1,6],[1,8],[2,7],[3,7],[4,6],[4,8],[5,6],[5,7]];
const cross=(m,offDiagonal=false)=>Array.from({length:3*m},(_,i)=>i).flatMap(i=>
  Array.from({length:3*m},(_,j)=>j).filter(j=>i<j&&
    Math.floor(i/m)!==Math.floor(j/m)&&(!offDiagonal||i%m!==j%m))
    .map(j=>[i,j]));
const b2=cross(2), b3=cross(3,true);
```

Here a2 is K_(2,2,2) minus a perfect matching; b2 is the full K_(2,2,2); b3 is K_(3,3,3) minus the three equal-index matchings between its shores. The a3 witness is a 14-edge subgraph of b3. Their respective minimum cut distances under allowed deletions are 3,3,4,4, confirmed independently by 192, 4608, 192, and 4608 deletion-plus-coloring checks. At k=2 there are precisely eight minimal links graphs for t=2: each is K_(2,2,2) minus a perfect matching. At t=3 there is just K_(2,2,2) at equality.

## Replay and the no-slot-loss boundary

A component fails to recover iff it can be assigned one prime dividing all its degrees. So for each known deletion set enumerate the 2^(remaining vertices) allowable prime assignments, and count links whose endpoints disagree. This is valid even for graphs with disconnected pre-damage blocks.

```js
function distance(T,E,s) {
  const C=[[2,3],[2,5],[3,5]], n=T.length;
  let best=Infinity;
  for(let z=0;z<1<<n;z++) {
    if(z.toString(2).replaceAll("0","").length!==s)continue;
    const L=T.map((_,i)=>i).filter(i=>!(z>>i&1));
    const F=E.filter(([i,j])=>!(z>>i&1)&&!(z>>j&1));
    for(let mask=0;mask<1<<L.length;mask++) {
      const col=[]; L.forEach((i,k)=>col[i]=C[T[i]][mask>>k&1]);
      best=Math.min(best,F.reduce((d,[i,j])=>d+(col[i]!==col[j]),0));
    }
  }
  return best;
}
const T2=[0,0,1,1,2,2], T3=[0,0,0,1,1,1,2,2,2];
for (const [T,E,s,d] of [[T2,a2,1,3],[T3,a3,2,3],[T2,b2,1,4],[T3,b3,2,4]])
  if(distance(T,E,s)!==d) throw Error("wrong distance");
for(const T of [[0,1,2],[0,0,1,2],[0,0,0,1,2],[0,0,1,1,2]]) {
  const full=T.flatMap((_,i)=>T.flatMap((_,j)=>i<j?[[i,j]]:[]));
  const best=[Infinity,Infinity];
  for(let s=0;s<1<<full.length;s++){
    const E=full.filter((_,i)=>s>>i&1),D=distance(T,E,0);
    for(const t of [2,3]) if(D>t)best[t-2]=Math.min(best[t-2],E.length);
  }
  console.log(T,best);
}
```

The four no-slot-loss rows by type multiplicities give respectively (none,none), (5,none), (5,7), (5,6) links. Missing a whole type is always impossible, so these exhaust the slot counts needed for the first two rows in the theorem. One five-slot optimal graph for t=3 joins a four-vertex matching to a universal vertex of the third color, making **two triangles sharing one vertex**. This is different from the disjoint ABC cycles optimal for one link loss.

The [Heawood repair types](https://github.com/eliottcassidy2000/math/blob/fae576085beb3bab9765e610a1d743cf79f0ac0b/05-knowledge/results/lagrange_blue_heawood_two_marked_three_guard_types_20261211.md) give another small exact repair-bank census. The [Paley seven precommitted erasure frame](https://github.com/eliottcassidy2000/absolute-shtuka/blob/10d309043c1b947924023018ee3cfb6096f108f4/sources/hardy-witt-integral-paley-seven-precommitted-two-erasure-split.md) instead asks all surviving terms to retain their weights, which is not allowed to be inferred from these graph repairs.
