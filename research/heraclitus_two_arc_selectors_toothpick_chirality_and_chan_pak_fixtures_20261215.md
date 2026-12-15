# Two-arc selectors, toothpick packets, and Hamilton-count blindness

The [concurrent K4 classification](https://github.com/eliottcassidy2000/math/blob/8eb432705fd8ffbd9d38b066d11bf60ea511c7ff/research/tournament-two-arc-rainbow-and-even-path-fourier-clock.md) agrees with the selector census. In contrast to the [strong five-vertex stack](https://github.com/eliottcassidy2000/math/blob/384eb2ee59afe9766863e2280867d60691797871/research/nine-clock-two-arc-tournament-likelihood-and-100-gap.md), the family below needs just four vertices per packet, with unique parsing via the ordered component sizes. The 99-to-101 diagonal is distinct from the [literal +100 charts](https://github.com/eliottcassidy2000/math/blob/b95b1226692784a527edba264083c1ae245a5f10/research/petersen-partner-two-arc-plus100-reader.md).

## Classify the universal two-dimensional square

There are exactly 24 labeled two-coordinate squares of the six-arc cube on four vertices that meet all four unlabeled tournament types. Every such square toggles two disjoint arcs. For any fixed disjoint pair of toggles, exactly eight of the sixteen assignments of the other arcs work, namely those with odd parity in the 2×2 matrix of directions *between* the toggled pairs.

Proof: Each universal square has a unique transitive point. In its total order 1,2,3,4, flipping an adjacent arc leaves the tournament transitive, so toggles must be chosen from 13,24,14. Of the three pairs, those containing 14 give the strongly connected type twice (once on flipping 14, once on flipping both). Only 13 and 24 give the four types. Their four scores are (0,1,2,3), (0,2,2,2), (1,1,1,3), (1,1,2,2), up to the order of the toggles. There are 4! labeled transitive orders. For a fixed pair of toggles the canonical cross matrix has three ones. Row or column permutations and reversing all arcs give all odd patterns, which exhaust the eight possibilities by the count.

The marked arcs are an actual opposite pair of edges of the tetrahedron, not arbitrary adjacent arcs. The Hamilton count of the selector is 1,3,3,5. Its two 3 states are converse to each other, so a scalar path count cannot recover the local handedness even with perfect precision.

## Grow a family on toothpick endpoints, with exact loss under counting

Use the actual [Applegate–Pol–Sloane process](https://arxiv.org/abs/1004.3036), placing a new toothpick at each exposed endpoint according to their rule. Assign one selector packet to each pick when born. Order picks by birth and break ties lexicographically by center and orientation. Between packets orient every arc forward. This is a definition of a family indexed by the geometric process, not an assertion that the interactions of the original lattice are ordinal sums.

The four local strong-component words are 1111, 13, 31, 4, where component sizes are in tournament order. Every word has total weight four. In a global ordered component word the original packet boundaries are at cumulative size multiples of four, so the packets recover uniquely even after forgetting all labels on the tournament. For m picks present, this gives exactly 4^m unlabeled outcomes of 2m independent arc toggles. Hamilton paths concatenate uniquely across the packets. Mark singleton-before-cycle as +, singleton-after-cycle as −. Recording path count H=3^a5^b and signed charge c gives the generating polynomial
```
(1 + x(z+z^(-1)) + y)^m
```
with monomial x^a y^b z^c. In particular the fibre over H=3^a5^b has size 2^a m!/(a!b!(m−a−b)!). Taking any 100 fixed packets all in their two cyclic types, keeping any other packets transitive, every charge −100,−98,…,100 occurs at one identical H=3^100. The signs are literal local source-versus-sink markers; they are not negative Hamilton counts. Compare the archive's [signed-response barrier](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/signed_responses_slope_classification_clock_barrier_20261105.md).

## Chan–Pak controls outside the product family

The product family cannot make 19, 163, 99, or 101. That is a restriction of this grammar only, not a missing value of the [Chan–Pak counting problem](https://www.math.ucla.edu/~pak/papers/DominoPermanent16.pdf#page=17). In the same least-significant-bit lexicographic arc convention as the replay, masks 17474 on six vertices and 159360650 on eight vertices give 19 and 163 paths respectively. There is an actual seven-vertex two-arc square crossing 100: start with mask 179906 and toggle the edges indexed 7 and 18 (zero-based lexicographic edges, disjoint). Its four counts are 99,103,87,101. The nearest two odd counts to 100 are opposite corners of the *same* marked square. This construction of a pair around 100 is separate from the signed ±100 fibre and from the use of 19 and 163 as discriminant magnitudes in π approximations.

```js

const P=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)P.push([i,j]);const sc=x=>{const D=[0,0,0,0];P.forEach(([i,j],k)=>D[(x>>k&1)?i:j]++);return D.sort().join("");};
const ans={disjoint:[],adjacent:[]};for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)for(let x=0;x<64;x++)if(!(x>>a&1)&&!(x>>b&1)){const v=[x,x^(1<<a),x^(1<<b),x^(1<<a)^(1<<b)].map(sc);if(new Set(v).size===4){const d=P[a].every(i=>!P[b].includes(i));ans[d?"disjoint":"adjacent"].push({a,b,x,v});}}
if(ans.disjoint.length!==24||ans.adjacent.length!==0)throw Error("K4 universal squares");

function h(n,b){const o=Array(n).fill(0);let k=0;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){if(b>>k++&1)o[i]|=1<<j;else o[j]|=1<<i;}const d=Array.from({length:1<<n},()=>new Int32Array(n));for(let i=0;i<n;i++)d[1<<i][i]=1;for(let m=1;m<1<<n;m++)for(let i=0;i<n;i++){let f=o[i]&~m;if(!d[m][i])continue;while(f){const u=f&-f;d[m|u][31-Math.clz32(u)]+=d[m][i];f^=u;}}return d.at(-1).reduce((a,b)=>a+b);}

const fixed=[63,63^2,63^16,63^2^16].map(x=>h(4,x));
const near=[0,1<<7,1<<18,(1<<7)^(1<<18)].map(x=>h(7,179906^x));
if(String(fixed)!=="1,3,3,5"||String(near)!=="99,103,87,101"||h(6,17474)!==19||h(8,159360650)!==163)throw Error("Hamilton census");
```
