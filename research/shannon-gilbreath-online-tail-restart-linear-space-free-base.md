# Restarting the exact online certificate without the whole base wheel graph

The earlier [four-million online proof](https://github.com/eliottcassidy2000/math/blob/6b28dfaa7950431208804d00b186f9de588e3690/research/shannon-gilbreath-seven-test-online-four-million-sharp161-ambiguous-endpoint.md) constructs a forward/backward wheel graph through its established base prefix. That base graph need not be stored, even if the final base layer has several possible positions. The exact restart needs only a short tail.

Suppose the base prefix B has an already certified common binary row d, and all earlier leading values are certified. In one forward pass on its own supplied bands find the last singleton position layer b≤B. Every prefix ending at b extends to one of the admissible paths at B: concatenation is independent at its forced position. Thus its row d is also binary. In a second forward pass find the last singleton layer a≤b−d−1. The final diagonal of the b-prefix through order d depends only on the last d+1 raw sites. All those sites lie between a and b. Factor the linked wheel graph only on that local tail with its two forced endpoints, and evaluate the final diagonal there. These two passes use only the current set of candidate wheel positions and a last-singleton record. No linked graph before a is retained or needed; all past rows already have the required certificate. The same online register then continues normally after b, checking the short collar from b through B again if b<B. The position recurrence is exact modular filtering of each candidate, so a bitmap of all possible future prime positions is also unnecessary.

The source below uses an odd-only sieve for a reproducible coarse fixture and direct modular membership. It does not use the actual raw magnitudes after constructing the input bands. In a real stream, fixture generation is unnecessary. The base initialization stores only the tail graph of b−a layers and one diagonal. The tail's length is data-dependent, not an asserted uniform finite bound. The persistent arity register can grow; this version removes the much larger base-layer graph and the position bitmap, not every form of memory growth.

At the regression test N=600000, B=524288, d=134, the tail begins at layer 524152, only 136 layers before b. At 589824 the complete checkpoint equals the previous full-base implementation: depth134, one open state, peak48, 13365026 diagonal requests, two compactions, 47759 closures.

```js
function fixture(N){const limit=Math.ceil(2*N*Math.log(2*N)),S=new Uint8Array((limit>>1)+1),lo=new Uint8Array(N),hi=new Uint8Array(N);let prev=0,j=0,lastPrime=0;for(let p=3;p<limit;p+=2)if(!S[p>>1]){if(p*p<limit)for(let k=p*p;k<limit;k+=2*p)S[k>>1]=1;if(prev){let x=(p-prev)/2;if(x>255)throw Error('raw overflow');let a=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);lo[j]=a;hi[j]=x<3?a:a+2;if(++j===N){lastPrime=p;break}}prev=p}if(j!==N)throw Error('sieve');return {lo,hi,lastPrime}}
function onlineTail(Q,N,baseN,cut){
 const {lo,hi,lastPrime}=fixture(N), allowed=p=>Q.every(q=>p===q||p%q);
 function next(cur,j){const a=[];for(let p of cur){let x=p+2*lo[j],y=p+2*hi[j];if(allowed(x))a.push(x);if(y!==x&&allowed(y))a.push(y)}return [...new Set(a)].sort((a,b)=>a-b)}
 function singleton(T){let cur=[3],t=0,p=3;for(let j=0;j<T;j++){cur=next(cur,j);if(!cur.length)throw Error('empty '+j);if(cur.length===1){t=j+1;p=cur[0]}}return [t,p]}
 let [end,endPos]=singleton(baseN);baseN=end;if(baseN-cut-1<0)throw Error('base too short');let [start,startPos]=singleton(baseN-cut-1);
 let L=[Int32Array.of(startPos)],cur0=[startPos];for(let j=start;j<baseN;j++){cur0=next(cur0,j);L.push(Int32Array.from(cur0))}if(cur0.length!==1||cur0[0]!==endPos)throw Error('end singleton');
 let live=new Set([endPos]),A=lo.slice(start,baseN),B=hi.slice(start,baseN);for(let i=baseN-start-1;i>=0;i--){let nt=new Set(),a=false,b=false,j=start+i;for(let p of L[i]){if(live.has(p+2*lo[j])){nt.add(p);a=true}if(live.has(p+2*hi[j])){nt.add(p);b=true}}if(lo[j]!==hi[j]&&(!a||!b)){if(a)B[i]=A[i];else A[i]=B[i]}L[i]=Int32Array.from(nt);live=nt}
 let blocks=[],last=0,canonical=A.slice();for(let t=1;t<L.length;t++)if(L[t].length===1){if(t-last>1){let opts=[],x=new Uint8Array(t-last);function dfs(i,p){if(opts.length>4096)throw Error('block width');if(i===t){opts.push(x.slice());return}let j=start+i;for(let a of lo[j]===hi[j]?[lo[j]]:[lo[j],hi[j]])if(L[i+1].includes(p+2*a)){x[i-last]=a;dfs(i+1,p+2*a)}}dfs(last,L[last][0]);if(opts.length>1){blocks.push({a:start+last,b:start+t,opts,pos:L[last][0]});canonical.set(opts[0],last)}}last=t}if(last!==baseN-start)throw Error('local singleton');
 let nodes=Array.from({length:256},()=>null),map=new Map();const arity=blocks.map(b=>b.opts.length),owner=new Int32Array(baseN-start).fill(-1);
 for(let v=0;v<blocks.length;v++){let b=blocks[v];owner.fill(v,b.a-start,b.b-start)}
 function node(v,c){if(c.every(x=>x===c[0]))return c[0];let k=v+','+c.join(','),z=map.get(k);if(z!==undefined)return z;z=nodes.length;nodes.push([v,c]);map.set(k,z);return z}
 function source(j){let v=owner[j-start];return v<0?canonical[j-start]:node(v,blocks[v].opts.map(x=>x[j-blocks[v].a]))}
 let memo=new Map(),pairs=0;
 function apply(x,y){if(x===y)return 0;if(x<256&&y<256)return Math.abs(x-y);if(x>y)[x,y]=[y,x];let key=x*4194304+y,z=memo.get(key);if(z!==undefined)return z;let X=nodes[x],Y=nodes[y],v=Math.min(X?X[0]:Infinity,Y?Y[0]:Infinity),c=Array.from({length:arity[v]},(_,i)=>apply(X&&X[0]===v?X[1][i]:x,Y&&Y[0]===v?Y[1][i]:y));z=node(v,c);memo.set(key,z);pairs++;return z}
 let prev=new Uint32Array(cut+1),arr=Uint32Array.from({length:cut+1},(_,i)=>source(baseN-cut-1+i)),tmp=arr.slice(),len=arr.length;
 for(let r=0;r<=cut;r++){prev[r]=arr[len-1];for(let i=0;i<len-1;i++)tmp[i]=apply(arr[i],arr[i+1]);[arr,tmp]=[tmp,arr];len--}if(prev[cut]>1)throw Error('base reset');
 const parity=(j,r)=>{let v=0;for(let b=r;;b=(b-1)&r){v^=lo[j-b]&1;if(!b)return v}};
 let states=[{p:endPos,d:cut,a:prev}],peak=1,compactions=0,closures=0,steps=0,stable=cut,provisional=cut,checks=[];
 function gc(){let old=nodes,T=new Int32Array(old.length).fill(-1);nodes=Array.from({length:256},()=>null);map=new Map();memo=new Map();function visit(x){if(x<256)return x;if(T[x]>=0)return T[x];let [v,c]=old[x],z=node(v,c.map(visit));T[x]=z;return z}for(let s of states)for(let r=0;r<=s.d;r++)s.a[r]=visit(s.a[r]);compactions++}
 function merge(ids,v,cache){if(ids.every(x=>x===ids[0]))return ids[0];let key=ids.join(','),z=cache.get(key);if(z!==undefined)return z;let u=Infinity;for(let x of ids)if(x>=256)u=Math.min(u,nodes[x][0]);if(u===Infinity)z=node(v,ids);else{let c=Array.from({length:arity[u]},(_,k)=>merge(ids.map(x=>x>=256&&nodes[x][0]===u?nodes[x][1][k]:x),v,cache));z=node(u,c)}cache.set(key,z);return z}
 for(let j=baseN;j<N;j++){let next=[],byPos=new Map();
 for(let s of states)for(let x of (lo[j]===hi[j]?[lo[j]]:[lo[j],hi[j]])){let p=s.p+2*x;if(!allowed(p))continue;let a=new Uint32Array(s.d+64),d=s.d;a[0]=x;
 for(let r=1;r<=d;r++){a[r]=apply(s.a[r-1],a[r-1]);steps++}
 while(a[d]>1&&d<j){let r=++d;if(r===a.length){let b=new Uint32Array(a.length+64);b.set(a);a=b}a[r]=apply(r-1<=s.d?s.a[r-1]:parity(j-1,r-1),a[r-1]);steps++}
 if(a[d]>1)throw Error(['fail',j,p,d]);a=a.slice(0,d+1);let C=byPos.get(p);if(!C){C=[];byPos.set(p,C)}if(!C.some(z=>z.d===d&&z.a.every((x,i)=>x===a[i]))){let z={p,d,a};C.push(z);next.push(z)}if(d>provisional)notify(['first',j+1,p,provisional,d]);provisional=Math.max(provisional,d);
 }
 if(!next.length)throw Error(['empty',j]);peak=Math.max(peak,next.length);
 if(byPos.size===1){let d=Math.max(...next.map(s=>s.d)),v=arity.length;arity.push(next.length);let A=new Uint32Array(d+1),cache=new Map();for(let r=0;r<=d;r++){let ids=next.map(s=>r<=s.d?s.a[r]:parity(j,r));A[r]=merge(ids,v,cache)}stable=d;states=[{p:next[0].p,d,a:A}];closures++}else states=next;
 if(nodes.length>120000||memo.size>240000)gc();
 if((j+1)%65536===0||j===N-1){let d=Math.max(...states.map(s=>s.d)),v=[j+1,d,stable,provisional,states.length,peak,steps,compactions,closures];checks.push(v);notify(v)}
 }
 return {Q,N,baseN,cut,start,endPos,prime:lastPrime,checks,peak,compactions,steps,pairs,closures,stable,provisional,final:Math.max(...states.map(s=>s.d)),positions:[...new Set(states.map(s=>s.p))]};
}


const r=onlineTail([3,5,7,11,13,61,151],600000,524288,134);
if(r.start!==524152||r.endPos!==7754113||r.final!==134||r.peak!==48||r.checks[0].join()!=="589824,134,134,134,1,48,13365026,2,47759")throw Error(JSON.stringify(r));
console.log(r);
```

This is an exact finite replay implementation and an inductive data-structure reduction, not an unconditional prime height theorem.
