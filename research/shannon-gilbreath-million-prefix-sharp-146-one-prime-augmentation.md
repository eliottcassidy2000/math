# Exact one-prime augmentation restores sharp binary row 146

The [original nine-prime wheel streams to 1,048,576 gaps at common binary row158](https://github.com/eliottcassidy2000/math/blob/84a84b3705543626cb8f8a0f6fed2fbccd4742ce/research/shannon-gilbreath-streaming-nine-wheel-renewal-million-gaps-158.md). The actual tape's earliest binary row is 146, and [Weil's broad wheel through 2609](https://github.com/eliottcassidy2000/math/blob/64efacb9c7f22bca3877c377f3679b8b810578ad/research/weil-gilbreath-million-prefix-zero-reads-sharp-binary146.md) certifies that sharp deadline.

Here the exact minimum augmentation of the original panel for row146 is **one prime**, with exactly two choices: **193 or 57587**. Thus {3,5,13,43,47,67,193,761,1223,1409} is sufficient with the same largest prime 1409. No exact gap or endpoint reads, only the same standard bands and parities. The earlier wall was already certified with the nine tests, so adding a prime cannot invalidate it.

## General exact arithmetic-panel compiler

In the wheel decision diagram, each variable is one independent subpath between forced singleton layers (the last may have multiple possible endpoints). A root-to-leaf path of a cell's decision diagram specifies a set of block options. It is a *cylinder* of full paths: all omitted block variables can be chosen independently. A terminal leaf >1 is a bad cylinder when the target is a binary row.

For each specified block option, factor all its candidate positions. If a position is prime it contributes no rejecting factor, since equality with the test prime is allowed. Otherwise keep all its prime divisors. The union over the specified block options is the complete rejection list of the cylinder: adding any prime from that list kills the cylinder. Conversely if no element of the union is tested, all specified options survive and every omitted variable can be filled using the actual prime path (which survives any divisibility panel). Thus that bad cylinder still has a feasible full path. This equivalence holds even for omitted variables with multiple choices, because the old wheel factorization cuts at singleton layers. Additional tests only restrict the local block options; they do not create any new path.

Consequently finding a smallest extra panel is exactly a hitting-set problem on the complete rejection lists of all bad decision leaves. An empty rejection list would signal a wheel-proof obstruction not repairable by further divisibility tests (e.g. a genuine-prime but skipped-prime alternative); there is no empty list here. Supersets can be removed from the hitting-set bank. The theorem works for any specified set of target cells, including wall outputs, not just a uniform row.

## Exact result at 146

Start at the established 524,288-gap binary reset at 134, hence also at 146. Stream the new half-gap prefix at **fixed depth146**, retaining exact decision nodes. The earlier seed proves all old row146 cells binary; only new rightmost cells need evaluation. At no point are the true raw magnitudes used as query answers.

Only three row146 cells have a nonbinary alternative, at zero-based normalized positions 733582,733584,733586. Each has two bad leaf cylinders. Across all six cylinders there are exactly two distinct complete prime-factor lists:
    {193,57587}
    {97,149,193,769,57587}.
The second is a superset of the first. The remaining hitting-set problem requires one test, and its two possible answers are exactly 193 and 57587. This proves minimum augmentation and classifies every one-prime augmentation, rather than merely finding a successful panel.

```js
function fixture(N){let S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){P.push(p);for(let k=p*p;k<S.length;k+=p)S[k]=1}if(P.length!==N+2)throw Error("sieve");const raw=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),lo=raw.map(x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1)),hi=lo.map(x=>x<3?x:x+2);return {P,raw,lo,hi};}
function streamWheel(Q,N,baseN=524288,cut=146){
 const {P,raw,lo,hi}=fixture(N),M=new Uint8Array(3+2*hi.reduce((a,b)=>a+b,0)+1).fill(1);for(let p of Q)for(let k=2*p;k<M.length;k+=p)M[k]=0;
 let base=3,L=[Int32Array.of(0)],pos=[3];for(let t=0;t<N;t++){base+=2*lo[t];pos.push(base);let u=hi[t]>lo[t],a=[];for(let k of L[t]){if(a.at(-1)!==k&&M[base+4*k])a.push(k);if(u&&M[base+4*(k+1)])a.push(k+1)}L.push(Int32Array.from(a))}
 let live=new Set(L[N]),A=lo.slice(),B=hi.slice();for(let t=N-1;t>=0;t--){let next=new Set,u=hi[t]>lo[t],a=false,b=false;for(let k of L[t]){if(live.has(k)){next.add(k);a=true}if(u&&live.has(k+1)){next.add(k);b=true}}if(u&&(!a||!b)){if(a)B[t]=A[t];else A[t]=B[t]}L[t]=Int32Array.from(next);live=next}
 let blocks=[],last=0,canonical=A.slice();for(let t=1;t<=N;t++)if(L[t].length===1||t===N){if(t-last>1||L[t].length!==1){let opts=[],x=new Uint8Array(t-last);function dfs(i,k){if(opts.length>4096)throw Error('block width');if(i===t){opts.push(x.slice());return}if(L[i+1].includes(k)){x[i-last]=lo[i];dfs(i+1,k)}if(hi[i]>lo[i]&&L[i+1].includes(k+1)){x[i-last]=hi[i];dfs(i+1,k+1)}}dfs(last,L[last][0]);if(opts.length>1){blocks.push({a:last,b:t,opts,pos:pos[last]+4*L[last][0]});canonical.set(opts[0],last)}}last=t}
 if(last!==N)throw Error('terminal multiple');

 let nodes=Array.from({length:256},()=>null),map=new Map();const arity=blocks.map(b=>b.opts.length),owner=new Int32Array(N).fill(-1);
 for(let v=0;v<blocks.length;v++){let b=blocks[v];owner.fill(v,b.a,b.b)}
 function node(v,c){if(c.every(x=>x===c[0]))return c[0];let k=v+','+c.join(','),z=map.get(k);if(z!==undefined)return z;z=nodes.length;nodes.push([v,c]);map.set(k,z);return z}
 function source(j){let v=owner[j];return v<0?canonical[j]:node(v,blocks[v].opts.map(x=>x[j-blocks[v].a]))}
 let memo=new Map(),pairs=0;
 function apply(x,y){if(x===y)return 0;if(x<256&&y<256)return Math.abs(x-y);if(x>y)[x,y]=[y,x];let key=x*4194304+y,z=memo.get(key);if(z!==undefined)return z;let X=nodes[x],Y=nodes[y],v=Math.min(X?X[0]:Infinity,Y?Y[0]:Infinity),c=Array.from({length:arity[v]},(_,i)=>apply(X&&X[0]===v?X[1][i]:x,Y&&Y[0]===v?Y[1][i]:y));z=node(v,c);memo.set(key,z);pairs++;return z}
 let prev=new Uint32Array(4096),cur=prev.slice(),d=cut,raise=0,compactions=0,steps=0;
 let arr=Uint32Array.from({length:d+1},(_,i)=>source(baseN-d-1+i)),tmp=arr.slice(),len=arr.length;
 for(let r=0;r<=d;r++){prev[r]=arr[len-1];for(let i=0;i<len-1;i++)tmp[i]=apply(arr[i],arr[i+1]);[arr,tmp]=[tmp,arr];len--}
 if(prev[d]>1)throw Error('base reset');
 const parity=(j,r)=>{let v=0;for(let b=r;;b=(b-1)&r){v^=lo[j-b]&1;if(!b)return v}}
 function gc(){let old=nodes,M=new Int32Array(old.length).fill(-1);nodes=Array.from({length:256},()=>null);map=new Map();memo=new Map();function visit(x){if(x<256)return x;if(M[x]>=0)return M[x];let [v,c]=old[x],z=node(v,c.map(visit));M[x]=z;return z}
 for(let r=0;r<=d;r++)prev[r]=visit(prev[r]);compactions++}

 let sets=new Map(),badCells=[],factCache=new Map(),witnesses=0,empty=0;
 function factors(v,k){let key=v+','+k,z=factCache.get(key);if(z)return z;let b=blocks[v],p=b.pos,F=new Set;for(let x of b.opts[k]){p+=2*x;let n=p,fs=[];for(let q of P){if(q*q>n)break;if(n%q===0){fs.push(q);while(n%q===0)n/=q}}if(n>1)fs.push(n);if(fs.length>1||fs[0]!==p){for(let q of fs)F.add(q)}}z=[...F];factCache.set(key,z);return z}
 function bad(x,j,F=[]){if(x<256){if(x>1){witnesses++;let z=[...new Set(F)].sort((a,b)=>a-b);if(!z.length)empty++;let k=z.join(',');if(!sets.has(k))sets.set(k,[j,x,z]);}return}
 let [v,c]=nodes[x];for(let k=0;k<c.length;k++)bad(c[k],j,F.concat(factors(v,k)))}
 for(let j=baseN;j<N;j++){cur[0]=source(j);for(let r=1;r<=d;r++){cur[r]=apply(prev[r-1],cur[r-1]);steps++}
 if(cur[d]>1){let old=witnesses;bad(cur[d],j);badCells.push([j-d,witnesses-old]);}
 [prev,cur]=[cur,prev];if(nodes.length>120000||memo.size>240000)gc();
 }
 let clauses=[...sets.values()].map(x=>x[2]);if(empty)throw Error(['empty',empty]);
 clauses.sort((a,b)=>a.length-b.length);let minimal=[];for(let L of clauses)if(!minimal.some(K=>K.every(x=>L.includes(x))))minimal.push(L);
 let best=Infinity,panels=new Set();function cover(A,S){if(!A.length){if(S.length<best){best=S.length;panels.clear()}if(S.length===best)panels.add(S.slice().sort((a,b)=>a-b).join(','));return}if(S.length>=best)return;let L=A.reduce((a,b)=>a.length<=b.length?a:b);for(let p of L)cover(A.filter(x=>!x.includes(p)),[...S,p])}cover(minimal,[]);
 return {Q,N,prime:P.at(-1),badCells,witnesses,clauses,minimal,best,panels:[...panels].map(s=>s.split(',').map(Number)),examples:[...sets.values()],steps,pairs};
}

const Q=[3,5,13,43,47,67,761,1223,1409],z=streamWheel(Q,1048576,524288,146);
if(z.best!==1||JSON.stringify(z.panels)!=="[[193],[57587]]"||JSON.stringify(z.minimal)!=="[[193,57587]]")throw Error(JSON.stringify(z));
console.log(z);
```

Factorization here is applied to inferred candidate positions, not measured internal prime positions. The reference prime list generated by the fixture is used as a trial-division list only; no raw query is made. The exact bad-cylinder list establishes sufficiency of the augmented panel by restriction of the original path space, without needing to approximate the new path graph.

This is a sharp finite renewal at the next doubling using one named extra prime; not a theorem that infinitely many future renewals can be paid by a finite wheel.
