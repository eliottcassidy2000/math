# Adaptive-length shadow inverse dial: uniform cost 13/6

2026-12-25. This is a bounded-lookahead certificate for the shadow inverse compiler, not ordinary Collatz descent.

Use the inverse token I_t(u)=(2^t u-2^{e(t)})/3, e(t)=1 for odd t, 2 for even t. On inputs u≡1 mod3, every t≥1 is integral. An exit-marked word is required to have output ≡1 mod3 at every step. Cost is the sum of its t's.

**Theorem (exact finite covering, then unconditional iteration).** Every integer u≡1 mod3 admits an exit-marked block of length 1≤k≤21 with cost ≤floor(13k/6). Thus for every s≥1 there exists a legal s-token word of fixed total cost C_s=ceil(13(s−1)/6)+41, independent of the input. This is a worst-case rate 13/6, not a mean.

Proof of finite cover: let D_k(r) be minimum exit-marked cost for u=1+3r mod 3^{k+1}, 0≤r<3^k. D_0=0. For an exit z=1+3r' at depth k−1, the predecessor classes from t=1,2 are (9r'+5)/2 and (9r'+7)/4 modulo M=3^{k+1}. For t+2 the predecessor is divided by 4 and costs 2 more. The multiplication by 1/4 is a single cycle of length 3^k on units congruent to 1 mod3 (LTE gives ord_M(4)=3^k). Seed from t=1,2, then take two sweeps on this cycle: a cheapest path never needs a full lap of positive cost. Costs saturate at 255, safely above all budgets here. This computes D through k=15.

Then maintain the set B_k of normalized residues having no affordable prefix of ANY length j≤k. Start B_0={0}; refine each residue r into r+d3^k for d=0,1,2, deleting those with D_{k+1}≤floor(13(k+1)/6). Earlier successes are stable under refinement, making this pruning exact. For k>15 evaluate feasibility recursively: for each t≤b−k+1, set d=(2^t(1+3r)−2^{e(t)}) mod 3^{k+1}; require d≡3 mod9, recurse on (d−3)/9 at k−1 and budget b−t. The arithmetic fits exactly in JS Number at the audited depths. The following exhaustive replay gives |B_k|:

|k|1|2|3|4|5|6|7|8|9|10|11|12|13|14|15|16|17|18|19|20|21|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|bad|1|3|8|22|61|127|304|735|1771|4255|10015|8685|11724|16077|20884|25210|27063|375|29|2|0|

The two normalized depth-20 survivors are 1158185409 and 2755276422. No depth-21 survivor. This is an exact exhaustive certificate, not a sample or asymptotic extrapolation.

To dial s tokens, reserve the last token. Greedily take affordable blocks while at least 21 preliminary tokens remain; finish the at most 20 leftover preliminary tokens by single-token exit-marked moves (t∈{1,2,4} suffices: enumerate u=1,4,7 mod9). Preliminary cost ≤(13/6)(s−1)+(4−13/6)20 < (13/6)(s−1)+40. The final token can be any positive length, so pad to C_s. The final exit need not retain the mark. All earlier exits retain it. This proves the claim. If positivity is required, start at u≥4: every exit-marked token preserves that lower bound (the sole smaller possibility at u=4,t=1 is unmarked), and the final pad has t≥5. For u=1 the first exit-marked token is also positive, since t=1 and t=2 give 0 and are unmarked.

The key comparison is with fixed-length blocks: their worst-case maxima through lengths 15,16,17 are 34,36,38. Adaptive stopping makes the exceptional cylinders much sparser; the worst allowable branch can borrow a longer block, without changing the final fixed duration. A cheaper mean under Haar alone does not prove this uniform bound. And even a uniform dial does not provide a smaller positive ordinary inverse rival: cost 13/6 remains above log_2(3), and the shadow token compiler is not the ordinary Collatz map.

## Replay (Node-compatible)
```js
const text=console.log;
function adaptive(K){let prev=new Uint8Array([0]),ratios=[[11,5],[35,16],[13,6]],bad=ratios.map(()=>[0]),out=[];function div2(v,M){return(v+(v%2?M:0))/2}function div4(v,M){return(v+((4-v%4)*(M%4)%4)*M)/4}
for(let k=1;k<=K;k++){let m=3**k,M=3*m,cur=new Uint8Array(m);cur.fill(255);for(let r=0;r<prev.length;r++){let c=prev[r],w=div2((9*r+5)%M,M),a=(w-1)/3;if(c+1<cur[a])cur[a]=c+1;w=div4((9*r+7)%M,M);a=(w-1)/3;if(c+2<cur[a])cur[a]=c+2}
let w=1,best=255;for(let pass=0;pass<2;pass++){for(let j=0;j<m;j++){let i=(w-1)/3;best=Math.min(255,best+2,cur[i]);cur[i]=best;w=div4(w,M)}}
for(let i=0;i<ratios.length;i++){let [a,b]=ratios[i],B=bad[i],n=[];for(let r of B)for(let d=0;d<3;d++){let v=r+d*prev.length;if(cur[v]*b>k*a)n.push(v)}bad[i]=n}
let res={k,bad:bad.map(x=>x.length),witness:bad.map(x=>x.slice(0,4))};text(res);out.push(res);prev=cur}return {out,prev,bad,ratios}}function extend(base,K){let {prev,bad,ratios}=base,m0=prev.length,k0=Math.round(Math.log(m0)/Math.log(3)),memo=new Map(),calls=0;
function can(k,r,b){if(b<k)return false;if(k===k0)return prev[r]<=b;let key=k+":"+r+":"+b;if(memo.has(key))return memo.get(key);calls++;let M=3**(k+1),w=3*r+1,ok=false;for(let t=1;t<=b-(k-1);t++){w=(w*2)%M;let d=(w-(t%2?2:4)+M)%M;if(d%9===3&&can(k-1,(d-3)/9,b-t)){ok=true;break}}memo.set(key,ok);return ok}
let m=m0;for(let k=k0+1;k<=K;k++){for(let i=0;i<ratios.length;i++){let [a,b]=ratios[i],B=bad[i],n=[];for(let r of B)for(let d=0;d<3;d++){let v=r+d*m;if(!can(k,v,Math.floor(k*a/b)))n.push(v)}bad[i]=n}let res={k,bad:bad.map(x=>x.length),first:bad.map(x=>x.slice(0,4)),calls,memo:memo.size};text(res);m*=3;if(bad.every(a=>a.length===0))break;}}

extend(adaptive(15),21);
```
