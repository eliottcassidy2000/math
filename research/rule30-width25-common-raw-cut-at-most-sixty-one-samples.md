# The shared width-24 extremizer has a 61-sample raw cut at width 25

The [127-sample raw obstruction](https://github.com/eliottcassidy2000/math/blob/dbb059f11b3ecebcae9b3c59bb630cadec1254fe/research/rule30-width25-common-raw-extremizer-cut.md) can be shortened to **61 samples** by starting at phase 82 of the common extremizer. Its 60-sample prefix is feasible; the last four unrestricted-state counts remain 854,1060,1299,0. This is stronger than merely pruning the two long cyclic witnesses with a projected stable set.

For raw unrestricted starts, independent exact checks give the following pairs (start phase, first empty sample):
```
(24,119) (28,115) (32,111) (36,107) (40,103)
(48,95)  (56,87)  (64,79)  (72,71)  (80,63) (82,61).
```
All terminate at the same phase and counts as in the [local clock](https://github.com/eliottcassidy2000/math/blob/c94920bef5c9823b7cdf564513d678e9f3c5e630/research/rule30-width25-common-failure-local-phase-clock.md). In fact the formula 143−k holds **at every phase k=15,…,82**: for a phase in between consecutive checked starts, the tape ending at the common failure sample contains the forbidden tape from the next checked start as a suffix, so is impossible. Its prefix through the preceding sample is a suffix of the feasible prefix from the previous checked start, and so is feasible. This shows exact intermediate phases without rerunning every phase. The shorter block is completely independent of stabilized projection.

Use the width-25 raw replay from the linked test:
~~~js
const w="13411134141341134111341411";
for(const k of [24,28,32,36,40,48,56,64,72,80,82]){
 const a=full25(w,k,140);
 if(a.length!==143-k||a.slice(-4).join()!=="854,1060,1299,0")
  throw Error(JSON.stringify({k,len:a.length,tail:a.slice(-4)}));
}
const tape=[...w].flatMap(g=>[1,...Array(+g).fill(0)]).join("");
const cut=tape.repeat(2).slice(82,143);
if(cut.length!==61)throw Error("cut");
~~~

No globally shortest forbidden substring is asserted, and this excludes only the shared maximizing trace, not all Rule 30 alternating-center histories.