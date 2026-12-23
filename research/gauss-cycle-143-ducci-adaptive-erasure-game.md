# Pass 158/223 — adaptive erasure game has no saving in the twenty-width Smith bank

Manifest 000143, title only. Independent continuation of [noisy bank and moments](https://github.com/eliottcassidy2000/math/commit/1186ae63d78a9498f8fb9fc4b6febeffecf4e460). The question is a concrete counterpart to Shannon's adaptive erasure saving: does feedback reduce the worst-case number of distinct prime histogram reads?

## Exact reduction with values, not only erasure patterns
A successful read set S identifies all profiles iff its uncovered matrix has full column rank. For arbitrary value-adaptive strategies, necessity at a common worst-case profile is also exact. For each rank-deficient S, fix a nonzero integer kernel vector supported on the uncovered k. There are only finitely many S. Choose one initial profile h* with every coordinate larger than the absolute value of every such kernel coordinate. Then h* and h*+z_S are nonnegative distinct profiles sharing N and all trusted moments, and give identical histograms on S. Consequently no deterministic adaptive rule can terminate on the transcript of h* before rank is full, regardless of how it uses histogram values to choose its next query. Any erasure policy in the rank game can be applied to that same profile. Conversely the rank game supplies a value-independent policy that works for every profile. This proves an exact worst-case reduction, not a restriction of decisions to erasure patterns.

Let S=successful queried primes, R=erased queried primes, b=remaining erasure allowance. States with full rank have value0. If even the complement of R has deficient rank, value infinity. Otherwise
V(S,R,b)=1+min_{p not in S union R} max(V(S+p,R,b), V(S,R+p,b−1))
where omit the second branch when b=0. Each query uses one previously unread physical bank, so recursion is finite. The adversary is allowed *up to* b erasures; no forced errors.

## Exact results
```
trusted moments m    adaptive costs E=0,1,2,3
0                    7,10,∞,∞
1                    6,9,∞,∞
2                    5,8,10,∞
3                    4,7,9,11
```
Every finite value equals the fixed-bank optimum, in sharp contrast with Shannon's separate residue-label model. All first primes except37 can be optimal in each feasible case. Prime37 is fundamentally redundant: its only covered type is k=37, dimension38, and h_37=v_19(N), since among even dimensions4,...,42 only38 has a factor19. A query at37 conveys no fresh information once N is known. This is a precise explanation for its absence, not merely a numerical observation.

## Integer replay
Use the good[mask] rank computation in pass157, separately for each m. For each feasible E run:
```js
let ps=[3,5,7,11,13,17,19,23,29,31,37,41],pop=new Uint8Array(4096);
for(let i=1;i<4096;i++)pop[i]=pop[i>>1]+(i&1);
let memo=new Map();
function rec(s,e){if(good[s])return 0;if(!good[4095^e])return 99;
 let key=s|(e<<12);if(memo.has(key))return memo.get(key);let best=99;
 for(let j=0;j<12;j++){let b=1<<j;if((s|e)&b)continue;let q=rec(s|b,e);if(pop[e]<E)q=Math.max(q,rec(s,e|b));if(q<99)best=Math.min(best,1+q);}
 memo.set(key,best);return best;
}
let answer=rec(0,0);
let first=ps.filter((p,j)=>{let b=1<<j,q=rec(b,0);if(E)q=Math.max(q,rec(0,b));return q+1===answer;});
```
State counts and first choices from replay:
[{"m":0,"res":[{"E":0,"q":7,"opts":[3,5,7,11,13,17,19,23,29,31,41],"states":3638},{"E":1,"q":10,"opts":[3,5,7,11,13,17,19,23,29,31,41],"states":26603}]},{"m":1,"res":[{"E":0,"q":6,"opts":[3,5,7,11,13,17,19,23,29,31,41],"states":3162},{"E":1,"q":9,"opts":[3,5,7,11,13,17,19,23,29,31,41],"states":23891}]},{"m":2,"res":[{"E":0,"q":5,"opts":[3,5,7,11,13,17,19,23,29,31,41],"states":2496},{"E":1,"q":8,"opts":[3,5,7,11,13,17,19,23,29,31,41],"states":19638},{"E":2,"q":10,"opts":[3,5,7,11,13,17,19,23,29,31,41],"states":72355}]},{"m":3,"res":[{"E":0,"q":4,"opts":[3,5,7,11,13,17,19,23,29,31,41],"states":1898},{"E":1,"q":7,"opts":[3,5,7,11,13,17,19,23,29,31,41],"states":15503},{"E":2,"q":9,"opts":[3,5,7,11,13,17,19,23,29,31,41],"states":59119},{"E":3,"q":11,"opts":[3,5,7,11,13,17,19,23,29,31,41],"states":141787}]}]
For the impossible entries, the full bank itself fails after the allowed number of erasures by the preceding distance theorem, so no adaptive rule can work. This is a finite exact certificate across the entire problem instance with arbitrary multiplicities.

Archive roots: [six-read adaptive feedback gain](https://github.com/eliottcassidy2000/math/commit/dadb42c1b48e7d41c5a87025cdbca75f0e3c8c72), [Newton valuation Mersenne braid](https://github.com/eliottcassidy2000/math/commit/af732063c48d36b15c937ad0d755c8a57a822ab9), [ternary four-cube adversarial erasure curve](https://github.com/eliottcassidy2000/math/commit/d94e38486bb28d2074e065a506ce913318126dc1). Next examine arithmetic alternative trusted checks and whether a single nonlinear receipt can outperform the ordinary moments.
