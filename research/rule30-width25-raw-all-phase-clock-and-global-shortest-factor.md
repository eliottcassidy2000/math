# Complete raw phase clock: 58 is globally shortest on the shared orbit

For the common cyclic width-24 maximizing word, the unrestricted width-25 first failure at every sample start, with the [published gap-share origin](https://github.com/eliottcassidy2000/math/blob/dbb059f11b3ecebcae9b3c59bb630cadec1254fe/research/rule30-width25-common-raw-extremizer-cut.md), is
```
n(k) = 60−k            (k=0,1,2)
     = 143−k           (k=3,…,82).
```
In particular the [58-sample inclusion-minimal cut](https://github.com/eliottcassidy2000/math/blob/c106b89956b81cb4c304a46bd1d2be05aac38169/research/rule30-width25-minimal-common-58-sample-cut.md) is also the **globally shortest forbidden factor of this particular periodic trace**, uniquely at phase two among the 83 starting sample phases. This is not a shortest-cut claim across all possible words. Extending the same raw counts shows that every phase's failure comes exactly **83 samples after** its [stable-projection failure](https://github.com/eliottcassidy2000/math/blob/25d9c8b3bc6e2c09d02120cde6a30dd5e2f82378/research/rule30-width25-all-phase-witness-countdown.md).

The new independent raw tests at phases 0,1,2 give 60,59,58; those at 3,4,6,8,10,12,14 give 140,139,137,135,133,131,129. All have the same last four counts 854,1060,1299,0. Interpolate monotonically between checked starts with the same first failure endpoint: every intermediate factor to the endpoint contains the failing suffix at the later checked phase, and its penultimate prefix is contained in the feasible prefix at the earlier checked phase. Merge this with the [15–82 raw clock](https://github.com/eliottcassidy2000/math/blob/2546c02338ed94de7cd72a8563584f5299472297/research/rule30-width25-common-raw-cut-at-most-sixty-one-samples.md).

~~~js
const w="13411134141341134111341411";
for(const k of [0,1,2,3,4,6,8,10,12,14]){
 const a=full25(w,k,160),want=(k<=2?60:143)-k;
 if(a.length!==want||a.slice(-4).join()!=="854,1060,1299,0")
  throw Error(JSON.stringify({k,want,got:a.length}));
}
~~~

The outer bit is free at every update. No conclusion about another width-25 extremizer or the actual singleton's alternation is assumed.