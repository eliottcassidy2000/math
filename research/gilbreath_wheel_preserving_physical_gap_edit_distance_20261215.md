# Exact costs of wheel-preserving Gilbreath parity repair

[The prime-sign code](https://github.com/eliottcassidy2000/math/blob/f711cecf059cd564b3326547a8eda526c07a7f6b/research/weil_gilbreath_parity_run_periodic_boolean_code_20261215.md) and its [linear-time distance decoder](https://github.com/eliottcassidy2000/math/blob/ea960503c6abcbe97c8e6e72241b44207fd868fd/research/ramanujan_gilbreath_linear_time_parity_run_distance_20261215.md) measure site edits. Here each moved label must keep its **own** residue in the wheel, and cost is total change to raw half-gaps. The labels after editing need not be prime or consecutive in any ambient sifted list.

## Free endpoint, bounded gaps: exact weighted decoding at one lower order

Start from strictly increasing positive odd labels p_0,...,p_n, with g_i=(p_(i+1)−p_i)/2 in [1,B]. Fix odd W and allow p'_i=p_i+2W z_i (z_i integral), with p'_0=p_0 and no restriction on final drift. The cap is retained when g'_i=g_i+W d_i in [1,B], d_i=z_(i+1)−z_i. Cost is Σ|g'_i−g_i|.

A gap whose requested bit stays the same can be left unchanged. To reverse one bit, d_i must be odd and its cheapest possibility costs W, attainable iff g_i−W≥1 or g_i+W≤B. If neither nearest choice fits, no more distant odd d_i fits. These choices are independent: integrate the d_i from z_0=0. The new labels are positive and ordered by their positive gaps and preserve every marked residue modulo 2W; opposite signs at different gaps never create a new constraint.

Therefore the exact minimum cost for constant parity c in row d of iterated half-gap differences is W times the weighted distance from the raw **gap** parity tape to Δ^d y=c. On mutable gaps the cost of a flip is 1; on frozen gaps it is +∞. This is a lower-order code than the one on prime signs because those signs have already been differenced once. Pool repeated or incomplete periods and run the published linear-time decoder on these costs. The convention d=0 is the constant-word case. For B≥2W, all gaps are mutable. For smaller B, a gap is frozen exactly when B−W<g_i≤W.

A single long interval of prime-sign flips may affect just its two endpoint gaps, so prime-sign edit count is not the right physical norm. Conversely an unchanged wheel phase can make even one desired gap flip impossible. The distinction is analogous to retaining joint clock reads instead of separately recentering their marginals, but the gap calculation is exact independently of the clock model.

## Anchors and displacement boxes: exact feasibility for a fixed target

Given a fixed requested gap-parity word, the allowed d_i form a finite step-two arithmetic progression: select parity g_i XOR requested bit inside [ceil((1−g_i)/W), floor((B−g_i)/W)]. To prohibit unbounded drift, require z_i in any specified integer interval (e.g. [−R,R], with final interval [0,0] when both endpoints are anchored). Iterate reachable sets for z_i. Each is a single step-two interval or empty, since Minkowski sum of two step-two intervals adds their endpoints, and intersection with an ordinary interval just rounds to the required parity. Backtracking supplies an exact bounded lift in O(n), and binary search on R yields exact minimum maximum displacement 2WR when feasible. This needs the target word fixed: choosing the target code word jointly with the displacement bounds is a separate problem.

## Actual-prime replay, relaxed edits

Use the first 20,000 starts on consecutive odd primes, 64 labels (63 gaps) per window, with d=26. In each window retain its own original cap B=max g_i. Each pair lists c=0,1; best means the minimum number of mutable gap flips among feasible windows, before multiplying by W.

| W | Feasible window counts | Minimum flips |
|---:|---:|---:|
| 1 | 20000, 20000 | 6, 6 |
| 3 | 20000, 20000 | 6, 6 |
| 5 | 19965, 19965 | 6, 6 |
| 15 | 7001, 7015 | 6, 6 |
| 35 | 25, 25 | 16, 16 |
| 105 | 0, 0 | infeasible |

At W=35 the minimum total half-gap change is 560, attained in the window starting at 155699 for both target parities (each target has its own repair); absolute changes of full gaps would sum to 1120. Verified the two-anchor interval recursion against explicit reachability at 29,886 finite steps. These are exact restricted distances from actual blocks, not a proof of pointwise code avoidance on actual primes.

```javascript
function cost(C,m){if(!m)return C.reduce((s,c)=>s+c[0],0);if(m===C.length)return C.reduce((s,c)=>s+Math.min(...c),0);const q=C.length/2,D=[];for(let j=0;j<q;j++){const [a,b]=C[j],[c,d]=C[j+q];D.push(m<=q?[a+c,b+d]:[Math.min(a+c,b+d),Math.min(a+d,b+c)]);}return cost(D,m<=q?m:m-q);}
function physical(g,W,B,d,c){let P=1;while(P<=d)P*=2;const C=Array.from({length:P},()=>[0,0]);for(let j=0;j<g.length;j++){let bit=(g[j]&1)^(c&&((j&d)===d)?1:0);C[j%P][bit^1]+=(g[j]-W>=1||g[j]+W<=B)?1:Infinity;}return cost(C,d);}
const primes=[],N=300000,S=new Uint8Array(N+1);for(let p=2;p<=N;p++)if(!S[p]){if(p>2)primes.push(p);for(let j=p*p;j<=N;j+=p)S[j]=1;}const gaps=primes.slice(1).map((v,i)=>(v-primes[i])/2);const out={};for(const W of [1,3,5,15,35,105]){let best=[Infinity,Infinity], feasible=[0,0],starts=[null,null];for(let i=0;i<20000;i++){const g=gaps.slice(i,i+63),B=Math.max(...g);for(const c of [0,1]){const h=physical(g,W,B,26,c);if(h<Infinity)feasible[c]++;if(h<best[c]){best[c]=h;starts[c]=primes[i];}}}out[W]={best,feasible,starts}}console.log(out);
```
