# Exact linked-prefix tolls, and the next doubling obstruction

## A linked-path plateau has an exact one-cell toll

Fix a final horizon and a family of admissible integer tapes at that horizon. At each smaller prefix use the projections of **this same family**. Allow no endpoint read. If all predecessor prefixes of length b−1 are binary at depth s, with s<b, then only the newly exposed right-edge cell of the length-b prefix can delay its binary deadline. Compute its **attained maximum** H at row s from the linked wheel paths, not an independent box of raw heights.

On each admissible tape the predecessor's right-edge value at time t≥s is a bit u_t. Write x_t for the new right-edge height. As long as the edge exists,

    max(0,x_(t+1)−1) = max(0,x_t−1−u_t).

This follows from |x_t−u_t|; once x_t≤1, the excess stays zero. If the raw parities are fixed, u_t is the same on every path and is the XOR of predecessor raw parity positions indexed by submasks of t. Hence the worst-case excess is exactly max(0,H−1−Σ u_t). No separate jointness approximation is involved: a path attaining H also sees the common toll. The first binary row is the first time the toll covers H−1 (or the edge disappears). If s was the first common binary row for length b−1, then the result is sharp over all rows at length b, because the fixed-horizon families project consistently. This extends [Gauss's true-tape Pascal toll](https://github.com/eliottcassidy2000/math/blob/b26f6319af02520ad4168af80848859be3d45fee/research/gauss-gilbreath-binary-frontier-eight-million-and-pascal-tolls.md) to an entire exact wheel family.

If raw parity is not fixed, keep the entrance height tied to its own predecessor bit stream. More precisely, maximize H_ω−1−Σω_t over the attainable bit histories ω, where H_ω is the maximum entrance height on that history, and take the positive part. A separately maximized entrance height and separately least toll are not an exact rule in that setting.

**Regression.** With starting prime 3, tests at 3 and 5, and bands ({1},{3,5},{4,6},{3,5},{7,9},{2}), exactly two linked completions remain. Their length-five prefixes agree at row two on (1,0,1); the new right edges have heights 3 and 1. Two common toll bits of value 1 give first binary row 4. This model is wheel-compatible, not a claim about consecutive primes. The independently terminated family is different: bands ({2},{3,5}) allow (2,3) and (2,5), with common deadline 2 if the empty row counts as binary. Adding a final singleton band {2} kills the second path at candidate position 21; the remaining (2,3,2) is already binary at row 1. Thus projection from an agreed final horizon is essential for a sharp monotone prefix frontier. This is separate from [online acquisition without future pruning](https://github.com/eliottcassidy2000/math/blob/a7dbf8f567c118b9b16f8c6bcfb00e721f47ee5f/research/shannon-gilbreath-online-wheel-stream-open-path-register-million-prefix.md).

## Two-million lower bound for the repaired panel

On 2,097,152 true half-gaps ending at 34,136,077, the actual first binary row is 161 (the three height-2 cells at row 160 have zero-based columns 1,094,263; 1,319,787; 1,319,791). But the previously repaired panel {3,5,13,43,47,67,193,761,1223,1409} does **not** force row 161 on the coarse tapes. Of the 348,991 legal, endpoint-balanced two-edit excursions (maximum raw span eight), exactly six still disagree at row 161. A candidate midpoint is shifted by +4 or −4; all proposed positions outside the closed excursion are unchanged. Complete rejection lists are:

| Edited raw indices | Prime factors of composite proposed positions |
|---|---|
| 1094423, 1094424 | 151, 112927 |
| 1319932, 1319935 | 11, 17, 53, 521, 35731, 39983, 1225361 |
| 1319942, 1319943 | 11, 1893757 |
| 1319942, 1319945 | 11, 23, 61, 341501, 905719, 1893757 |
| 1319942, 1319946 | 11, 23, 31, 53, 61, 409, 341501, 905719, 1893757 |
| 1319944, 1319945 | 61, 341501 |

Three disjoint witnesses are the first, third and sixth lists. The second forces 11 rather than 1,893,757 in a size-three hitting set. Thus **exactly three additional primes** are needed to reject the six two-edit witnesses; the minimum-maximum repair is **{11,61,151}**. The only other triples independently replace 61 by 341,501 or 151 by 112,927. This is a lower bound for unrestricted linked paths with the old panel retained and a sufficient repair **only for the tested two-edit family**; it is not yet an unrestricted binary-161 certificate. For example, raw edits 1319942 and 1319943 give the proposed midpoint 20,831,327 = 11 × 1,893,757 and two height-eight cells at row 161.

The atlas [staircase address versus survival](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) separates address from height; here the entrance height is the only integer mark after the previous prefix turns binary. The [sharp million-gap one-prime repair](https://github.com/eliottcassidy2000/math/blob/2ddf7769d826727723f33d35572092b5dfd0c89b/research/shannon-gilbreath-million-prefix-sharp-146-one-prime-repair.md) shows why the deadline and test panel are separate parameters. A growing sequence of verified finite repairs does not prove indefinite renewal.

## Replays

```js
function rows(a){const r=[a];while(r.at(-1).length>1){const v=r.at(-1);r.push(v.slice(1).map((x,i)=>Math.abs(x-v[i])));}return r;}
function check(F){
 const b=F[0].length, before=F.map(a=>rows(a.slice(0,-1))),after=F.map(rows);
 let s=before[0].findIndex((r,i)=>before.every(a=>a[i].every(x=>x<=1)));
 if(s<0)s=b-1;
 const common=F.every(a=>a.every((x,i)=>!((x^F[0][i])&1)));
 const duty=F.map(()=>0),H=after.map(a=>a[s].at(-1));let deadline=b;
 for(let t=s;t<b;t++){
  const observed=after.map(a=>Math.max(0,a[t].at(-1)-1));
  const predicted=H.map((v,i)=>Math.max(0,v-1-duty[i]));
  if(observed.join()!==predicted.join())throw Error([F,t,s,observed,predicted]);
  if(observed.every(v=>!v))deadline=Math.min(deadline,t);
  if(t<b-1)before.forEach((a,i)=>{
    const z=a[t].at(-1);
    if(common){let p=0;for(let j=t;;j=(j-1)&t){p^=F[i][b-2-j]&1;if(!j)break;}if(z!==p)throw Error("pascal");}
    duty[i]+=z;
  });
 }
 const direct=after[0].findIndex((r,t)=>after.every(a=>a[t].every(x=>x<=1)));
 if(deadline!==(direct<0?b:direct))throw Error("deadline");
 return [s,Math.max(...H),deadline];
}
const regression=check([[1,3,4,5,7,2],[1,3,6,3,7,2]]);
if(regression.join()!=="2,3,4")throw Error(regression);
let s=0xa137390;const rng=n=>((s=Math.imul(1664525,s)+1013904223>>>0)>>>12)%n;
for(let k=0;k<3600;k++){
 const n=2+rng(28), p=Array.from({length:n},()=>rng(2));
 const F=Array.from({length:2+rng(5)},()=>Array.from({length:n},(_,i)=>k&1?2*rng(15)+p[i]:rng(30)));
 check(F);
}
console.log({regression,tests:3600});
console.log(new Function(`function cool(a){
 let t=0;while(a.some(x=>x>1)){
  a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));t++;
 }return t;
}
let layer=[{p:3,w:[],bands:[],d:0}];let witness=null;
const choices=[[1],[2],[3,5],[4,6],[7,9],[8,10],[11,13],[12,14]];
const allowed=v=>[3,5].every(p=>v===p||v%p!==0);
function rec(P,b,left){
 if(!left)return;
 const d=Math.max(...P.map(z=>cool(z.w)));
 for(const a of choices){
  const Q=P.flatMap(s=>a.filter(x=>allowed(s.p+2*x)).map(x=>({p:s.p+2*x,w:s.w.concat(x)})));
  if(!Q.length)continue;const e=Math.max(...Q.map(z=>cool(z.w)));
  if(e<d){witness={bands:b.concat([a]),old:d,next:e,P,Q};return;}
  rec(Q,b.concat([a]),left-1);if(witness)return;
 }
}
for(let len=2;len<=7&&!witness;len++)rec(layer,[],len);
return witness;`)());
```

```js

function run(N=1048576,D=146){
 const F=new Uint8Array(36000001),p=[];for(let i=3;p.length<N+1;i+=2)if(!F[i]){p.push(i);for(let j=i*i;j<F.length;j+=2*i)F[j]=1;}
 const R=[Uint8Array.from(p.slice(1),(v,i)=>(v-p[i])/2)],d=Int8Array.from(R[0],x=>x<3?0:((x-3)&2)?-2:2);
 for(let t=1;t<=D;t++){const a=R[t-1],b=new Uint8Array(a.length-1);for(let i=0;i<b.length;i++)b[i]=Math.abs(a[i]-a[i+1]);R.push(b);}
 if(R.some(x=>x[0]>1)||R[D].some(x=>x>1))throw Error("actual");
 const Q=[3,5,13,43,47,67,193,761,1223,1409],hits=[],hist=new Int32Array(D+2);let cnt=0;
 const comp=new Uint8Array(F.length);for(const q of Q)for(let k=q+q;k<comp.length;k+=q)comp[k]=1;
 let A=new Int16Array(3*D+200),B=A.slice();
 function fold(j,k){
   let l=j,h=k;for(let i=j;i<=k;i++)A[i-j]=R[0][i]+(i===j||i===k?d[i]:0);
   for(let t=1;t<=D;t++){
    const L=Math.max(0,l-1), H=Math.min(h,N-t-1),a=R[t-1],b=R[t];let lo=H+1,hi=L-1;
    for(let i=L;i<=H;i++){const v=Math.abs((i>=l&&i<=h?A[i-l]:a[i])-(i+1<=h&&i+1>=l?A[i+1-l]:a[i+1]));B[i-L]=v;if(v!==b[i]){lo=Math.min(lo,i);hi=i;}}
    if(lo>hi)return [t,[]];
    if(t===D){const dif=[];for(let i=lo;i<=hi;i++)if(B[i-L]!==b[i])dif.push([i,b[i],B[i-L]]);return [D+1,dif];}
    if(lo>L)B.copyWithin(0,lo-L,hi-L+1);[A,B]=[B,A];l=lo;h=hi;
   }
 }
 let maxSpan=0;
 for(let j=0;j<N-1;j++)if(d[j]){
   for(let k=j+1;k<N&&!comp[p[k]+2*d[j]];k++)if(d[k]===-d[j]){
    if(k-j>=A.length-D-2)throw Error("width");maxSpan=Math.max(maxSpan,k-j);
    cnt++;const [t,dif]=fold(j,k);hist[t]++;
    if(dif.length)hits.push([j,k,p[j],p[k+1],dif]);
   }
 }
 return {N,D,end:p.at(-1),cnt,hits,maxSpan,last:[...hist].map((n,i)=>[i,n]).filter(x=>x[1]).slice(-13)};
}

const a=run(2097152,161);
if(a.end!==34136077||a.cnt!==348991||a.hits.length!==6)throw Error(a);
console.log(a);
```

## Longer replay of the six witnesses

Their individual first fully binary rows are **164, 169, 184, 170, 170, 176**, in table order. Thus **184 is sharp for the whole two-edit family under the old panel**, not just a bound of 162 or a claim about how long the displayed cells can last. Every other admissible two-edit excursion had already rejoined by 161. A wide local window suffices for the longer check; outside each edited cone the original row is already binary from 161 onward.

```js
const r=new Function("H",`const N=2097152,D=240,F=new Uint8Array(36000001),p=[];
for(let i=3;p.length<N+1;i+=2)if(!F[i]){p.push(i);for(let j=i*i;j<F.length;j+=2*i)F[j]=1;}
const records=H.map(({j,k,d})=>{
 let x=Uint8Array.from(p.slice(j-D,k+D+2),(y,i)=>i?(y-p[j-D+i-1])/2:0).slice(1),y=x.slice();y[D]+=d;y[D+k-j]-=d;
 let death=null,binary=null,last=[];
 for(let r=0;r<=D;r++){
   if(!y.some(q=>q>1)&&binary===null)binary=r;
   if(x.every((q,i)=>q===y[i])){death=r;break;}
   if(r>=161)last.push([r,Math.max(...y)]);
   x=x.slice(1).map((v,i)=>Math.abs(v-x[i]));y=y.slice(1).map((v,i)=>Math.abs(v-y[i]));
 }
 return {j,k,binary,death,latest:last.slice(-3)};
});return records;`)([{"j":1094423,"k":1094424,"d":-2},{"j":1319932,"k":1319935,"d":-2},{"j":1319942,"k":1319943,"d":2},{"j":1319942,"k":1319945,"d":2},{"j":1319942,"k":1319946,"d":2},{"j":1319944,"k":1319945,"d":2}]);
if(r.map(v=>v.binary).join()!=="164,169,184,170,170,176")throw Error(r);
console.log(r);
```

## Unrestricted upper replay: the three-prime repair is sufficient and optimal with the old panel held fixed

The full linked-path decision-diagram run now certifies **the common binary row 161** with the 13-test panel

    {3,5,11,13,43,47,61,67,151,193,761,1223,1409}.

No magnitude, endpoint, or intermediate prime position is given. The terminal set is derived and is the singleton {34,136,077}. There are 184,369 nontrivial path blocks. Exact pruning based on suffix reachability preserves all feasible paths. Each row evaluates absolute differences as functions on those shared block choices, not on independently boxed gaps. There are 10 nonconstant cells at 159, three at 160, and none at 161, where the largest height is 1. The wall passes along the entire fold. Compaction only deletes IDs unreachable from the current row. The run uses 46,957,676 memoized nonterminal applications. The actual predecessor row rules out any earlier binary deadline.

Thus the three disjoint lower-bound lists from two-edit witnesses apply to the unrestricted upper bound too: **three** added primes are necessary and sufficient when retaining the previous ten, and **151** is the least possible largest added prime. This does not minimize cardinality over entirely new panels or cover indefinite renewal.

```js

function fixture(N){let S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){P.push(p);for(let k=p*p;k<S.length;k+=p)S[k]=1}if(P.length!==N+2)throw Error("sieve");const raw=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),lo=raw.map(x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1)),hi=lo.map(x=>x<3?x:x+2);return {P,raw,lo,hi};}
function addWheel(Q,N,D=256){
 const {P,raw,lo,hi}=fixture(N),M=new Uint8Array(3+2*hi.reduce((a,b)=>a+b,0)+1).fill(1);for(let p of Q)for(let k=2*p;k<M.length;k+=p)M[k]=0;
 let base=3,L=[Int32Array.of(0)],pos=[3];for(let t=0;t<N;t++){base+=2*lo[t];pos.push(base);let u=hi[t]>lo[t],a=[];for(let k of L[t]){if(a.at(-1)!==k&&M[base+4*k])a.push(k);if(u&&M[base+4*(k+1)])a.push(k+1)}L.push(Int32Array.from(a))}
 let live=new Set(L[N]),A=lo.slice(),B=hi.slice();for(let t=N-1;t>=0;t--){let next=new Set,u=hi[t]>lo[t],a=false,b=false;for(let k of L[t]){if(live.has(k)){next.add(k);a=true}if(u&&live.has(k+1)){next.add(k);b=true}}if(u&&(!a||!b)){if(a)B[t]=A[t];else A[t]=B[t]}L[t]=Int32Array.from(next);live=next}
 let blocks=[],last=0,canonical=A.slice();for(let t=1;t<=N;t++)if(L[t].length===1||t===N){if(t-last>1||L[t].length!==1){let opts=[],x=new Uint8Array(t-last);function dfs(i,k){if(opts.length>4096)throw Error('block width');if(i===t){opts.push(x.slice());return}if(L[i+1].includes(k)){x[i-last]=lo[i];dfs(i+1,k)}if(hi[i]>lo[i]&&L[i+1].includes(k+1)){x[i-last]=hi[i];dfs(i+1,k+1)}}dfs(last,L[last][0]);if(opts.length>1){blocks.push({a:last,b:t,opts,pos:pos[last]+4*L[last][0]});canonical.set(opts[0],last)}}last=t}
 if(last!==N)throw Error('terminal multiple');
 let nodes=Array.from({length:256},()=>null),map=new Map();const arity=blocks.map(b=>b.opts.length);
 function node(v,c){if(c.every(x=>x===c[0]))return c[0];let k=v+','+c.join(','),z=map.get(k);if(z!==undefined)return z;z=nodes.length;nodes.push([v,c]);map.set(k,z);if(z>3900000)throw Error('node cap');return z}
 let a=Uint32Array.from(canonical),b=a.slice();
 for(let v=0;v<blocks.length;v++){let {a:i,b:j,opts}=blocks[v];for(let k=i;k<j;k++)a[k]=node(v,opts.map(x=>x[k-i]));}
 let memo=new Map(),pairs=0;
 function apply(x,y){if(x===y)return 0;if(x<256&&y<256)return Math.abs(x-y);if(x>y)[x,y]=[y,x];let key=x*4194304+y,z=memo.get(key);if(z!==undefined)return z;let X=nodes[x],Y=nodes[y],v=Math.min(X?X[0]:Infinity,Y?Y[0]:Infinity),c=Array.from({length:arity[v]},(_,i)=>apply(X&&X[0]===v?X[1][i]:x,Y&&Y[0]===v?Y[1][i]:y));z=node(v,c);memo.set(key,z);pairs++;return z;}
 const maxnode=x=>x<256?x:Math.max(...nodes[x][1].map(maxnode));
 let stats=[],peak=0,full=null,compactions=0;
 function gc(n){const old=nodes,M=new Int32Array(old.length).fill(-1);nodes=Array.from({length:256},()=>null);map=new Map();function visit(x){if(x<256)return x;if(M[x]>=0)return M[x];let [v,c]=old[x];let z=node(v,c.map(visit));M[x]=z;return z}for(let i=0;i<n;i++)a[i]=visit(a[i]);compactions++;}
 for(let t=0;t<=D+2;t++){
 if(maxnode(a[0])>1)throw Error(['wall',t]);let non=0,max=0;for(let i=0;i<N-t;i++){non+=+(a[i]>=256);if(a[i]<256)max=Math.max(max,a[i])}
 if(t%10===0||t>=D-2){stats.push([t,non,nodes.length,pairs,max]);}
 if(non===0&&max<=1){full=t;break}if(t===D+2)break;if(t%2===0&&nodes.length>380000)gc(N-t);memo=new Map();for(let i=0;i<N-t-1;i++)b[i]=apply(a[i],a[i+1]);[a,b]=[b,a];
 }
 return {Q,N,prime:P.at(-1),term:[...L[N]].map(k=>pos[N]+4*k),blocks:blocks.length,stats,first:blocks[0]?.a,nodes:nodes.length,pairs,full,compactions};
}


const v=addWheel([3,5,11,13,43,47,61,67,151,193,761,1223,1409],2097152,161);
if(v.full!==161||v.term.join()!=="34136077"||v.blocks!==184369)throw Error(v);
console.log(v);
```
