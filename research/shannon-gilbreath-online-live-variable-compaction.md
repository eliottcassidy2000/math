# The online register can forget closed variable indices, not just nodes

The [singleton-tail restart](https://github.com/eliottcassidy2000/math/blob/b01b0e328ae7d4ebe17a0cca08786d3d455bfdce/research/shannon-gilbreath-online-tail-restart-linear-space-free-base.md) already discards the full initial wheel graph. A second compaction removes monotonically growing closed-block variable numbers.

Every right-ending cell of order r depends only on the final r+1 raw sites. At a current prefix j, all retained cells have r≤d (or the maximum of the live state resets). Every closed block entirely outside those final d+1 raw sites is independent of them, because it ends at a singleton layer. Its options cannot change a retained cell. The reduced ordered decision diagram has no node labeled by such an irrelevant block, since every child would agree and is collapsed by construction. Consequently at most d+1 closed-block variables can actually be live in the entire diagonal register (including all open path states, which share the same preceding closed blocks). Their arities remain data-dependent, but the accumulated number of earlier singleton closures is not a memory requirement.

To collect, mark all nodes reachable from the current diagonals; collect their variable labels, sort, and rename in order to 0,...,k−1. Preserve each variable's arity and recanonicalize the reachable node DAG. Variable order is unchanged, and every pointwise operation/merge is conjugated by the renaming. Also skip creation of a new variable when a singleton position has just one distinct surviving diagonal. Thus a bounded-depth, bounded-branching regime admits a bounded register even for unlimited length; this does not prove that regime for primes. A raw input stream need store only its recent tail, although the finite replay fixture below retains its coarse bands.

The regression used the seven-test panel through 600000 gaps. On the 524288 base, it still gives depth134, peak48, 15445778 diagonal requests, 55143 closures and correct endpoint8960477. The sampled compacted variable table never had more than four live variables, despite 55,143 closures. The implementation triggers collection by 512 allocated variable indices as well as node and memo size.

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


const r=onlineTail([3,5,7,11,13,61,151],600000,524288,134);
if(r.final!==134||r.largestLive!==4||r.positions[0]!==8960477)throw Error(JSON.stringify(r));
console.log(r);
```

Finite exact implementation; no claim of an infinite reset or bounded-branching theorem.
