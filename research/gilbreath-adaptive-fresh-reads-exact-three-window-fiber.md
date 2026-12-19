# Exact adaptive fresh-read tradeoff in actual prime cones

The [nonadaptive tradeoff](https://github.com/eliottcassidy2000/math/blob/e637018e1323e14846e05cf65d63a0127c08df13/research/gilbreath-cap14-span-tag-versus-fresh-read-overhead.md) selects all fresh cells before seeing their answers. In the same cap-14 audit at width at least five, allow adaptive distinct fresh second-bit reads. For D=2t+e+1≤5, the minimum maximum number Q to use **no span tag** is:
```
(t,e)     (0,0) (0,1) (0,2) (0,3) (0,4) (1,0) (1,1) (1,2) (2,0)
Q            2     3     4     5     6     5     6     7     8
```
Feedback saves two reads at four erasures, one at two or three erasures or one lie plus two erasures, and none at two lies. For D≤5 and D≤Q below the listed threshold, the existing two-symbol scheme is optimal. For D≥6 the optimal alphabet sizes are unchanged: the actual-prime pair conflicts have fewer than D separating sites even in the whole cone. An adaptive adversary can erase the first e differing answers and distribute the rest among the two lie allowances, so feedback cannot overcome those conflicts.

The worst case is the [actual three-label fiber](https://github.com/eliottcassidy2000/math/blob/222fd10f7064eb6553b4e27d4545024bee869acb/research/gilbreath-noisy-span-tradeoff-actual-prime-certificates.md), with isolating-cell capacities (6,3,3) in the cited nonadaptive census. Every other wheel fiber either has one label throughout or admits a fixed bank of five separating sites, so can finish in at most D reads. For the three labels normalize each useful cell so just its singleton label answers one. Keep the three unused capacities, the three remaining lie allowances (−1 for impossible), and the remaining erasure budget. Before seeing an answer, spend one unit of the selected capacity. An answer decrements incompatible allowances, or spends one common erasure. The value of the state is one plus the minimum over permitted probes of the maximum over possible answers. This gives both bounds by backward induction. Within each type cells are interchangeable; constant cells can be skipped by simulating their common truthful answer, which is feasible for every candidate and preserves all lie allowances.

```js
function solve(t,e){const memo=new Map();function f(c,b,e){if(b.filter(x=>x>=0).length<=1)return 0;let key=[c,b,e].join('|');if(memo.has(key))return memo.get(key);let z=99;for(let i=0;i<3;i++)if(c[i]){let d=c.slice();d[i]--;let vals=[0,1].map(ans=>f(d,b.map((v,j)=>Math.max(-1,v-(ans!==+(i===j)))),e));if(e)vals.push(f(d,b,e-1));z=Math.min(z,1+Math.max(...vals));}memo.set(key,z);return z}return f([6,3,3],[t,t,t],e);}
const cases=[[0,0,2],[0,1,3],[0,2,4],[0,3,5],[0,4,6],[1,0,5],[1,1,6],[1,2,7],[2,0,8]];
for(const [t,e,q] of cases)if(solve(t,e)!==q)throw [t,e,q];
```
The sentinel 99 represents impossibility, above all available reads. The terminal value zero when no candidate survives is immaterial to the maximum. This is an exact result for translated capped cones, not the prime-2 wall.
