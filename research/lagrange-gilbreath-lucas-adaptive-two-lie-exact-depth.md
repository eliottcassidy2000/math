# Two lies cost exactly sixteen adaptive Lucas membership reads at width 64

This extends the [single-lie result](https://github.com/eliottcassidy2000/math/blob/f767c3f87fa321989d84f27e35fbbc88f070a0a8/research/nemenyi-gilbreath-lucas-adaptive-one-lie-exact.md), where 12 adaptive reads are necessary and sufficient. At width 64, with fresh repeats permitted and at most **two total silently wrong answers**, the exact worst-case depth is **16**. The fixed cost is **478** by the [laminar tree formula](https://github.com/eliottcassidy2000/math/blob/c3d3996528c0e540811ab7b0e0f8fe43dddc9471/research/riemann-gilbreath-laminar-fixed-fault-budgets.md): required pair distance five costs 2·179+120. Each additional announced erasure costs exactly one adaptive attempt: skip erased attempts in the strategy, or adversarially erase the first s attempts for the lower bound.

Other exact adaptive depths in the same repeatable literal-query model:

| Width | Two lies | Three lies |
|---:|---:|---:|
| 4 | 9 | 12 |
| 8 | 11 | 14 |
| 16 | 13 | 16 |
| 32 | 14 | 18 |
| 64 | 16 | |

The counting lower bound for two lies at width 64 is only 14. Both depth 14 and depth 15 are excluded by the exact legal-query recurrence.

## Exact decision test

A candidate has a *unique* lie count for any fixed transcript: count discrepancies against that candidate at the queries actually asked. Partition the tables into masks V_i for i=0,…,e lies already used. For the yes branch of a query with yes set U, the new i-mask is (V_i∩U)∪(V_(i−1)∖U); the no branch exchanges U and its complement. Every retained table and every allowed error placement is represented.

With d remaining answers, a table in V_i can generate Σ_{j≤e−i} binom(d,j) distinct transcripts. Even for an adaptive tree, different sets of lie locations yield different transcript words (at the first differing location the same question is asked and opposite bits answered). Therefore a state whose total weight exceeds 2^d cannot be solved. This is only a pruning condition. The recurrence examines every legal literal cut on the live tables and accepts it only when **both** children are solvable with d−1 queries, stopping at at most one candidate. Complementary cuts can be cached together because yes and no are exchanged. A unanimous query after restricting to the live set is included if it came from a legal nontrivial cut; globally trivial queries are needless because the solver can ignore an answer already known to be irrelevant.

The active Lucas families are generated from 0≤j<2P with equivalent signatures identified. The search gives an upper certificate by successful cuts and a lower certificate by exhaustion, without any inference from observed average decoding. It is a readout result for local charge tables, not a new finite prime-tail cap or an infinite-wall proof.

```js
function sgn(s,j){let out=new Set();for(let k=0;k<j+s;k++){let w=0n;for(let i=0;i<s;i++)if(0<=k-i&&k-i<=j&&(((k-i)&j)===k-i))w|=1n<<BigInt(i);if(w)out.add(w);}return out;}
const pop=m=>{let c=0;while(m){m&=m-1n;c++;}return c;};

function exact(s,e,maxK){
 const P=1<<Math.ceil(Math.log2(s)),S=[],ids=new Set();
 for(let j=0;j<2*P;j++){let x=sgn(s,j),k=[...x].sort().join(',');if(!ids.has(k)){ids.add(k);S.push(x);}}
 const N=S.length,Q=new Map(),full=(1n<<BigInt(N))-1n;
 for(let i=0;i<N;i++)for(const q of S[i])Q.set(q,(Q.get(q)??0n)|(1n<<BigInt(i)));
 const uniq=new Set(); for(let v of Q.values()){if(v>=(v^full))v^=full;if(v)uniq.add(v);}
 const masks=[...uniq],memo=new Map(),pc=new Map(),count=v=>{if(!pc.has(v))pc.set(v,pop(v));return pc.get(v);};
 const W=Array.from({length:maxK+1},(_,d)=>Array.from({length:e+1},(_,k)=>{let s=1,c=1;for(let j=1;j<=k&&j<=d;j++){c=c*(d+1-j)/j;s+=c;}return s;}));
 let tries=0;
 function weight(V,d){return V.reduce((z,v,i)=>z+count(v)*W[d][e-i],0);}
 function f(V,d){
  const S=V.reduce((a,b)=>a|b,0n);if(count(S)<=1)return true;
  if(!d||weight(V,d)>2**d)return false;
  const z=d+';'+V.join(',');if(memo.has(z))return memo.get(z);
  const cap=2**(d-1),cand=new Map();tries++;
  for(let v of masks){
   let u=v&S,w=S^u;if(w<u)[u,w]=[w,u];if(cand.has(u))continue;
   const Y=V.map((v,i)=>(v&u)|(i?V[i-1]&w:0n)), Z=V.map((v,i)=>(v&w)|(i?V[i-1]&u:0n));
   const l=weight(Y,d-1),r=weight(Z,d-1);
   if(Math.max(l,r)<=cap)cand.set(u,[Math.max(l,r),Y,Z,l,r]);}
  for(const [,Y,Z,l,r]of [...cand.values()].sort((a,b)=>a[0]-b[0])){
   if(l<r?f(Z,d-1)&&f(Y,d-1):f(Y,d-1)&&f(Z,d-1)){memo.set(z,true);return true;}}
  memo.set(z,false);return false;
 }
 const V=[full,...Array(e).fill(0n)], trace=[];
 for(let d=1;d<=maxK;d++){if(N*W[d][e]>2**d)continue;const ok=f(V,d);trace.push([d,ok,tries]);if(ok)return {s,e,N,d,trace};}
 return {s,e,N,trace};
}
const widths=[4,8,16,32,64];
const two=widths.map(s=>exact(s,2,16));
if(two.map(x=>x.d).join()!=="9,11,13,14,16")throw Error('two-lie budget');
const three=widths.slice(0,4).map(s=>exact(s,3,18));
if(three.map(x=>x.d).join()!=="12,14,16,18")throw Error('three-lie budget');
console.log({two,three});

```
