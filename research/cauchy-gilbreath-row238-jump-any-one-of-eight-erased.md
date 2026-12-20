# The row-238 jump window survives loss of any one of the eight tests

Take the old eight-prime bank Q={3,5,7,11,13,61,809,5897}, and omit any one of its tests. Using only arrived half-gap bands and the initial anchor 3, **all 15,001 right-edge cells at row 238** for stopping prefixes 10,655,000 through 10,670,000 are still binary. This certifies the new jump region only, not the full 16,777,216-gap tape under test loss. Every one-erasure panel has two possible endpoints at the last stop: 192,190,333 and 192,190,337.

In the streaming replay, the last forced singleton at or before 10,655,000 is 10,654,988 if test 3 is lost and 10,655,000 in the seven other cases. Use the exact band graph for the old diagonal at that singleton; no endpoint is supplied. Then advance each candidate diagonal by exact differences at every new stop. The largest diagram frontier admits 8,181 records after omitting 3, 119 after omitting 5, 104 after omitting 7, and 40 for each other erasure. These are internal path-diagonal states, not distinct positions. The maximum required depth inside the window is 238 in all eight runs.

## The upper source has a second predecessor

[Littlewood's named source](https://github.com/eliottcassidy2000/math/blob/1d79e2d5ad3d95c980a47b7b39a0e9a7a51cd91e/research/littlewood-row238-eight-jumps-one-source-and-band-gate.md) at append 10,655,461 has actual half-gap 124, upper band value 126. From the actual predecessor the upper branch dies after two subsequent bands. The full forward replay verifies the same bound **even from the extra shifted predecessor when test 5 is lost**. No other single loss admits 126 at all.

| Layer | Positions with a history using 126 at the shock, on loss of 5 |
|---:|---|
| 10,655,460 | Pred candidates before the mark: 191,912,783 and 191,912,795 |
| 10,655,461 | 191,913,035 from the actual predecessor; 191,913,047 from the shifted one |
| 10,655,462 | 191,913,055 and 191,913,067 |
| 10,655,463 | none |

The shifted 126 branch initially lands on a genuine future prime, so primality at just that vertex would not reject it. The two-band guard depends on preserving the band index and the marked branch. One of those endpoints, 191,913,067, is again a genuine future prime.

The [actual sharp row](https://github.com/eliottcassidy2000/math/blob/a5edeb9ec85fbb94cb7ed8d2145299e7eeaeb477/research/weil-gilbreath-sixteen-million-actual-sharp-row238.md), [intact-bank regional certificate](https://github.com/eliottcassidy2000/math/blob/4a45d7801f8d639c7224ac5bb09448b7fb4ce932/research/gauss-gilbreath-row238-eight-prime-zero-delay-jump-window.md), and [higher-resolution height read](https://github.com/eliottcassidy2000/math/blob/3e9d64d770e6ed335aa7499d37e469765822b26d/research/cauchy-gilbreath-row238-shock-height-ambiguity-prime29.md) are different statements. For method, the [marked Collatz clock](https://github.com/eliottcassidy2000/math/blob/9f65a78112db21d59ea1dcfe068d855499cf6bdb/05-knowledge/results/cauchy_a000568_cross_field_dictionary_20261211.md) supplies the address-vs-orbit distinction, and the [source staircase](https://github.com/eliottcassidy2000/math/blob/5a134146f325553c2c150c6b02e45236ee1e2a34/research/gilbreath_opposite_staircases_causal_source_exception_20261213.md) distinguishes a named source from its potential cone.

## Replay

```js
const notify=()=>{};
function fixture(N){const limit=Math.ceil(2*N*Math.log(2*N)),S=new Uint8Array((limit>>1)+1),lo=new Uint8Array(N),hi=new Uint8Array(N);let prev=0,j=0,lastPrime=0;for(let p=3;p<limit;p+=2)if(!S[p>>1]){if(p*p<limit)for(let k=p*p;k<limit;k+=2*p)S[k>>1]=1;if(prev){let x=(p-prev)/2;if(x>255)throw Error('raw overflow');let a=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);lo[j]=a;hi[j]=x<3?a:a+2;if(++j===N){lastPrime=p;break}}prev=p}if(j!==N)throw Error('sieve');return {lo,hi,lastPrime}}

function onlineTail(Q,N,baseN,cut,dataset){
 const {lo,hi,lastPrime}=dataset,small=[],other=[];let period=1;for(let q of Q)if(period*q<=1000000){small.push(q);period*=q}else other.push(q);let mask=new Uint8Array(period).fill(1);for(let q of small)for(let j=0;j<period;j+=q)mask[j]=0;let maxQ=Math.max(...Q);const allowed=p=>p<=maxQ?Q.every(q=>p===q||p%q):!!mask[p%period]&&other.every(q=>p%q);
 function next(cur,j){const a=[];for(let p of cur){let x=p+2*lo[j],y=p+2*hi[j];if(allowed(x))a.push(x);if(y!==x&&allowed(y))a.push(y)}return [...new Set(a)].sort((a,b)=>a-b)}
 function singleton(T){let cur=[3],t=0,p=3;for(let j=0;j<T;j++){cur=next(cur,j);if(!cur.length)throw Error('empty '+j);if(cur.length===1){t=j+1;p=cur[0]}}return [t,p]}
 let [end,endPos]=singleton(baseN);baseN=end;if(baseN-cut-1<0)throw Error('base too short');let [start,startPos]=singleton(baseN-cut-1);
 let L=[Int32Array.of(startPos)],cur0=[startPos];for(let j=start;j<baseN;j++){cur0=next(cur0,j);L.push(Int32Array.from(cur0))}if(cur0.length!==1||cur0[0]!==endPos)throw Error('end singleton');
 let live=new Set([endPos]),A=lo.slice(start,baseN),B=hi.slice(start,baseN);for(let i=baseN-start-1;i>=0;i--){let nt=new Set(),a=false,b=false,j=start+i;for(let p of L[i]){if(live.has(p+2*lo[j])){nt.add(p);a=true}if(live.has(p+2*hi[j])){nt.add(p);b=true}}if(lo[j]!==hi[j]&&(!a||!b)){if(a)B[i]=A[i];else A[i]=B[i]}L[i]=Int32Array.from(nt);live=nt}
 let blocks=[],last=0,canonical=A.slice();for(let t=1;t<L.length;t++)if(L[t].length===1){if(t-last>1){let opts=[],x=new Uint8Array(t-last);function dfs(i,p){if(opts.length>4096)throw Error('block width');if(i===t){opts.push(x.slice());return}let j=start+i;for(let a of lo[j]===hi[j]?[lo[j]]:[lo[j],hi[j]])if(L[i+1].includes(p+2*a)){x[i-last]=a;dfs(i+1,p+2*a)}}dfs(last,L[last][0]);if(opts.length>1){blocks.push({a:start+last,b:start+t,opts,pos:L[last][0]});canonical.set(opts[0],last)}}last=t}if(last!==baseN-start)throw Error('local singleton');
 let nodes=Array.from({length:256},()=>null),map=new Map();let arity=blocks.map(b=>b.opts.length),owner=new Int32Array(baseN-start).fill(-1);
 for(let v=0;v<blocks.length;v++){let b=blocks[v];owner.fill(v,b.a-start,b.b-start)}
 function node(v,c){if(c.every(x=>x===c[0]))return c[0];let k=v+','+c.join(','),z=map.get(k);if(z!==undefined)return z;z=nodes.length;nodes.push([v,c]);map.set(k,z);return z}
 function source(j){let v=owner[j-start];return v<0?canonical[j-start]:node(v,blocks[v].opts.map(x=>x[j-blocks[v].a]))}
 let memo=new Map(),pairs=0;
 function apply(x,y){if(x===y)return 0;if(x<256&&y<256)return Math.abs(x-y);if(x>y)[x,y]=[y,x];let key=x*4194304+y,z=memo.get(key);if(z!==undefined)return z;let X=nodes[x],Y=nodes[y],v=Math.min(X?X[0]:Infinity,Y?Y[0]:Infinity),c=Array.from({length:arity[v]},(_,i)=>apply(X&&X[0]===v?X[1][i]:x,Y&&Y[0]===v?Y[1][i]:y));z=node(v,c);memo.set(key,z);pairs++;return z}
 let prev=new Uint32Array(cut+1),arr=Uint32Array.from({length:cut+1},(_,i)=>source(baseN-cut-1+i)),tmp=arr.slice(),len=arr.length;
 for(let r=0;r<=cut;r++){prev[r]=arr[len-1];for(let i=0;i<len-1;i++)tmp[i]=apply(arr[i],arr[i+1]);[arr,tmp]=[tmp,arr];len--}if(prev[cut]>1)throw Error('base reset');
 const parity=(j,r)=>{let v=0;for(let b=r;;b=(b-1)&r){v^=lo[j-b]&1;if(!b)return v}};
 let states=[{p:endPos,d:cut,a:prev}],peak=1,compactions=0,closures=0,steps=0,stable=cut,provisional=cut,checks=[];

 let largestVars=arity.length,largestLive=0;
 function gc(){let old=nodes,T=new Int32Array(old.length).fill(-1),seen=new Uint8Array(old.length),U=new Set;
 function mark(x){if(x<256||seen[x])return;seen[x]=1;let [v,h]=old[x];U.add(v);for(let y of h)mark(y)}
 for(let s of states)for(let r=0;r<=s.d;r++)mark(s.a[r]);
 let list=[...U].sort((a,b)=>a-b),rename=new Map(list.map((x,i)=>[x,i]));arity=list.map(v=>arity[v]);largestLive=Math.max(largestLive,arity.length);
 nodes=Array.from({length:256},()=>null);map=new Map();memo=new Map();
 function visit(x){if(x<256)return x;if(T[x]>=0)return T[x];let [v,h]=old[x],z=node(rename.get(v),h.map(visit));T[x]=z;return z}
 for(let s of states)for(let r=0;r<=s.d;r++)s.a[r]=visit(s.a[r]);compactions++}
 function merge(ids,v,cache){if(ids.every(x=>x===ids[0]))return ids[0];let key=ids.join(','),z=cache.get(key);if(z!==undefined)return z;let u=Infinity;for(let x of ids)if(x>=256)u=Math.min(u,nodes[x][0]);if(u===Infinity)z=node(v,ids);else{let c=Array.from({length:arity[u]},(_,k)=>merge(ids.map(x=>x>=256&&nodes[x][0]===u?nodes[x][1][k]:x),v,cache));z=node(u,c)}cache.set(key,z);return z}
 for(let j=baseN;j<N;j++){let next=[],byPos=new Map();
 for(let s of states)for(let x of (lo[j]===hi[j]?[lo[j]]:[lo[j],hi[j]])){let p=s.p+2*x;if(!allowed(p))continue;let a=new Uint32Array(s.d+64),d=s.d;a[0]=x;
 for(let r=1;r<=d;r++){a[r]=apply(s.a[r-1],a[r-1]);steps++}
 while(a[d]>1&&d<j){let r=++d;if(r===a.length){let b=new Uint32Array(a.length+64);b.set(a);a=b}a[r]=apply(r-1<=s.d?s.a[r-1]:parity(j-1,r-1),a[r-1]);steps++}
 if(a[d]>1)throw Error(['fail',j,p,d]);a=a.slice(0,d+1);let C=byPos.get(p);if(!C){C=[];byPos.set(p,C)}if(!C.some(z=>z.d===d&&z.a.every((x,i)=>x===a[i]))){let z={p,d,a};C.push(z);next.push(z)}if(d>provisional)notify(['first',j+1,p,provisional,d]);provisional=Math.max(provisional,d);
 }
 if(!next.length)throw Error(['empty',j]);peak=Math.max(peak,next.length);
 if(byPos.size===1&&next.length===1){stable=next[0].d;states=next;closures++}else if(byPos.size===1){let d=Math.max(...next.map(s=>s.d)),v=arity.length;arity.push(next.length);let A=new Uint32Array(d+1),cache=new Map();for(let r=0;r<=d;r++){let ids=next.map(s=>r<=s.d?s.a[r]:parity(j,r));A[r]=merge(ids,v,cache)}stable=d;states=[{p:next[0].p,d,a:A}];closures++}else states=next;
 largestVars=Math.max(largestVars,arity.length);if(nodes.length>120000||memo.size>240000||arity.length>512)gc();
 if((j+1)%65536===0||j===N-1){let d=Math.max(...states.map(s=>s.d)),v=[j+1,d,stable,provisional,states.length,peak,steps,compactions,closures];checks.push(v);notify(v)}
 }
 gc();return {Q,N,baseN,cut,start,endPos,largestVars,largestLive,prime:lastPrime,checks,peak,compactions,steps,pairs,closures,stable,provisional,final:Math.max(...states.map(s=>s.d)),positions:[...new Set(states.map(s=>s.p))]};
}



function mark(Q,V){
 const {lo,hi}=V, first=10655455,shock=10655461,last=10655502;
 const small=[],other=[];let period=1;for(const q of Q)if(period*q<=1000000){period*=q;small.push(q)}else other.push(q);
 const wheel=new Uint8Array(period).fill(1);for(const q of small)for(let k=0;k<period;k+=q)wheel[k]=0;
 const max=Math.max(...Q),accept=x=>x<=max?Q.every(q=>x===q||x%q):!!wheel[x%period]&&other.every(q=>x%q);
 let F=[3], tags=[0],G=[],T=[], log=[],peak=1;
 for(let j=0;j<last;j++){
  for(let i=0;i<F.length;i++){
   const p=F[i],a=lo[j],b=hi[j];
   for(let v=a;v<=b;v+=2){
    const x=p+2*v;if(!accept(x))continue;
    const tag=j+1===shock?(v===126?2:1):tags[i];
    if(x===G.at(-1)) T[T.length-1]|=tag;else{G.push(x);T.push(tag);}
   }
  }
  if(!G.length)throw Error("lost actual");
  if(j+1>=first)log.push([j+1,G.length,G.length<=12?G.slice():null,G.filter((_,i)=>T[i]&2).slice(0,12),T.filter(t=>t&2).length]);
  [F,G]=[G,F];[tags,T]=[T,tags];G.length=T.length=0;peak=Math.max(peak,F.length);
 }
 return {peak,log};
}
const Q=[3,5,7,11,13,61,809,5897],N=10670000,V=fixture(N);
for(let i=0;i<Q.length;i++){
 const x=onlineTail(Q.filter(q=>q!==Q[i]),N,10655000,238,V);
 if(x.provisional!==238||x.final!==238||x.peak!==[8181,119,104,40,40,40,40,40][i]||
   x.baseN!==(i===0?10654988:10655000)||x.positions.join()!=="192190333,192190337")throw Error(JSON.stringify(x));
 const rows=mark(Q.filter(q=>q!==Q[i]),V).log.filter(r=>r[4]);
 if(i===1){
   if(JSON.stringify(rows.map(r=>[r[0],r[3]]))!=="[[10655461,[191913035,191913047]],[10655462,[191913055,191913067]]]")throw Error(JSON.stringify(rows));
 }else if(rows.length)throw Error(JSON.stringify(rows));
}
```
