# Online symbolic renewal: no future bands needed at intermediate prefixes

The [ten-prime augmentation by 193](https://github.com/eliottcassidy2000/math/blob/2ddf7769d826727723f33d35572092b5dfd0c89b/research/shannon-gilbreath-million-prefix-sharp-146-one-prime-augmentation.md) gives the sharp binary row146 at 1,048,576 gaps. Earlier streaming used the final prefix's backward-pruned wheel graph and therefore relied on the final supplied coarse band tape to determine which earlier paths can extend. Here we eliminate that dependence: using only the coarse bands actually supplied **up to each intermediate prefix**, we certify the leading wall and a moving common binary row across every prefix between the base singleton cut 524,277 and 1,048,576.

The panel is {3,5,13,43,47,67,193,761,1223,1409}. It starts from the [established binary row134 at the doubled prefix](https://github.com/eliottcassidy2000/math/blob/72e13fafadbc56af496aebe82efcd03d637d691c97906625c/research/shannon-gilbreath-same-nine-prime-wheel-doubles-prefix-binary-134.md), for the original nine tests and hence for this subset of paths. (The pinned reference commit is 72e13fafadbc56af496aebe82efcd03d637d691c97906625c if resolving the linked path; see also the original same-nine-prime replay.) Choose the last singleton forward layer at or before 524,288; it is 524,277 under the augmented panel. Every path reaching this singleton extends to the observed 524,288-prefix because the singleton position is shared, so the earlier prefix's row134 is also binary. No exact raw value or endpoint is supplied.

## Online open-path register

At a singleton wheel position, the preceding ambiguity is a completed independent block. Retain one exact previous right-ending diagonal as a multiway decision diagram in the closed block variables, and its already certified binary depth d.

When the next coarse band arrives, each allowed candidate gap determines one or two successor positions; retain **every** admissible successor (no backward test against any future band). Each distinct open-block path carries its own previous right-ending diagonal and certified binary reset. Its new raw gap is fixed on this path, while earlier closed-block choices remain symbolic. Compute the new exact diagonal by pointwise absolute difference from the old one. Beyond the old reset depth, any needed older right-boundary value is the known Lucas parity, not an extrapolated magnitude. Continue the new diagonal to its first binary cell, thereby proving that this entire path prefix has a binary row and a binary final apex. Its earlier original leading wall is inherited from the preceding prefix. The largest reset over all current path states certifies a common whole binary row for the current coarse data alone.

Two open states with the same candidate position, identical symbolic diagonal IDs, and identical reset depth have identical future evolution and can be merged. Their earlier wall safety was proved already. At a singleton position, all remaining open paths concatenate independently with all earlier closed-block choices. Merge them into one new multiway decision variable, keeping the old variable order: recursively expand the earliest old variable appearing in the candidate functions; when all are terminals, form a node on the new open-path variable; collapse equal children. All prior resets smaller than the maximal reset are extended by exact parity. This creates the exact diagonal of the closed block without storing its full raw histories.

This induction proves the online claim at each prefix, even those with several wheel-valid terminal positions that will disappear later. The maximum number of distinct open states and the depth can of course grow; the method is a finite exact transfer rule, not a proof that its resources are bounded indefinitely.

## Exact replay

The only lookahead is the initial base certificate; after its last singleton cut all updates use one new band at a time. A fixed upper bound for constructing the divisibility-test array is a storage choice, not a supplied prime position. The input fixture creates the bands/parities, and the checker uses them without reading the true raw array.

On the million-gap tape, the online provisional depth never exceeds 146, and the largest open register has 145 states. The exact checkpoints are (prefix, current universal reset, closed-block reset, largest provisional reset so far, open state count, peak open state count, pair requests, compactions, singleton closures):
```
524288 134 134 134 18 18 10720 0 0
589824 134 134 134 1 117 18366710 5 39152
655360 134 134 134 1 117 37035188 10 77992
720896 134 134 134 3 117 55078556 15 117149
786432 146 146 146 1 145 74965693 21 155851
851968 146 146 146 1 145 95086829 26 194726
917504 146 146 146 1 145 115497045 31 233565
983040 146 146 146 1 145 135808127 36 272352
1048576 146 146 146 1 145 156547865 42 311150
```

At 524,288 there are still 18 distinct open states, all with reset134. At 720,896 there are three, again all at134. At the final prefix all surviving paths have the single inferred terminal position 16,290,089 and common binary row146. These are not future-pruned claims. The actual tape's sharp final reset is also146.

```js
function fixture(N){let S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){P.push(p);for(let k=p*p;k<S.length;k+=p)S[k]=1}if(P.length!==N+2)throw Error("sieve");const raw=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),lo=raw.map(x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1)),hi=lo.map(x=>x<3?x:x+2);return {P,raw,lo,hi};}
function onlineStream(Q,N,baseN=524288,cut=134){
 const {P,raw,lo,hi}=fixture(N),M=new Uint8Array(3+2*hi.reduce((a,b)=>a+b,0)+1).fill(1);for(let p of Q)for(let k=2*p;k<M.length;k+=p)M[k]=0;
 let base=3,L=[Int32Array.of(0)],pos=[3];for(let t=0;t<baseN;t++){base+=2*lo[t];pos.push(base);let u=hi[t]>lo[t],a=[];for(let k of L[t]){if(a.at(-1)!==k&&M[base+4*k])a.push(k);if(u&&M[base+4*(k+1)])a.push(k+1)}L.push(Int32Array.from(a))}
 while(L[baseN].length!==1)baseN--;let live=new Set(L[baseN]),A=lo.slice(),B=hi.slice();for(let t=baseN-1;t>=0;t--){let next=new Set,u=hi[t]>lo[t],a=false,b=false;for(let k of L[t]){if(live.has(k)){next.add(k);a=true}if(u&&live.has(k+1)){next.add(k);b=true}}if(u&&(!a||!b)){if(a)B[t]=A[t];else A[t]=B[t]}L[t]=Int32Array.from(next);live=next}
 let blocks=[],last=0,canonical=A.slice();for(let t=1;t<=baseN;t++)if(L[t].length===1||t===baseN){if(t-last>1||L[t].length!==1){let opts=[],x=new Uint8Array(t-last);function dfs(i,k){if(opts.length>4096)throw Error('block width');if(i===t){opts.push(x.slice());return}if(L[i+1].includes(k)){x[i-last]=lo[i];dfs(i+1,k)}if(hi[i]>lo[i]&&L[i+1].includes(k+1)){x[i-last]=hi[i];dfs(i+1,k+1)}}dfs(last,L[last][0]);if(opts.length>1){blocks.push({a:last,b:t,opts,pos:pos[last]+4*L[last][0]});canonical.set(opts[0],last)}}last=t}
 if(last!==baseN||L[baseN].length!==1)throw Error('base not singleton');


 let nodes=Array.from({length:256},()=>null),map=new Map();const arity=blocks.map(b=>b.opts.length),owner=new Int32Array(baseN).fill(-1);
 for(let v=0;v<blocks.length;v++){let b=blocks[v];owner.fill(v,b.a,b.b)}
 function node(v,c){if(c.every(x=>x===c[0]))return c[0];let k=v+','+c.join(','),z=map.get(k);if(z!==undefined)return z;z=nodes.length;nodes.push([v,c]);map.set(k,z);return z}
 function source(j){let v=owner[j];return v<0?canonical[j]:node(v,blocks[v].opts.map(x=>x[j-blocks[v].a]))}
 let memo=new Map(),pairs=0;
 function apply(x,y){if(x===y)return 0;if(x<256&&y<256)return Math.abs(x-y);if(x>y)[x,y]=[y,x];let key=x*4194304+y,z=memo.get(key);if(z!==undefined)return z;let X=nodes[x],Y=nodes[y],v=Math.min(X?X[0]:Infinity,Y?Y[0]:Infinity),c=Array.from({length:arity[v]},(_,i)=>apply(X&&X[0]===v?X[1][i]:x,Y&&Y[0]===v?Y[1][i]:y));z=node(v,c);memo.set(key,z);pairs++;return z}
 let prev=new Uint32Array(cut+1),arr=Uint32Array.from({length:cut+1},(_,i)=>source(baseN-cut-1+i)),tmp=arr.slice(),len=arr.length;
 for(let r=0;r<=cut;r++){prev[r]=arr[len-1];for(let i=0;i<len-1;i++)tmp[i]=apply(arr[i],arr[i+1]);[arr,tmp]=[tmp,arr];len--}if(prev[cut]>1)throw Error('base reset');
 const parity=(j,r)=>{let v=0;for(let b=r;;b=(b-1)&r){v^=lo[j-b]&1;if(!b)return v}};
 let states=[{p:pos[baseN]+4*L[baseN][0],d:cut,a:prev}],peak=1,compactions=0,closures=0,steps=0,stable=cut,provisional=cut,checks=[];
 function gc(){let old=nodes,T=new Int32Array(old.length).fill(-1);nodes=Array.from({length:256},()=>null);map=new Map();memo=new Map();function visit(x){if(x<256)return x;if(T[x]>=0)return T[x];let [v,c]=old[x],z=node(v,c.map(visit));T[x]=z;return z}for(let s of states)for(let r=0;r<=s.d;r++)s.a[r]=visit(s.a[r]);compactions++}
 function merge(ids,v,cache){if(ids.every(x=>x===ids[0]))return ids[0];let key=ids.join(','),z=cache.get(key);if(z!==undefined)return z;let u=Infinity;for(let x of ids)if(x>=256)u=Math.min(u,nodes[x][0]);if(u===Infinity)z=node(v,ids);else{let c=Array.from({length:arity[u]},(_,k)=>merge(ids.map(x=>x>=256&&nodes[x][0]===u?nodes[x][1][k]:x),v,cache));z=node(u,c)}cache.set(key,z);return z}
 for(let j=baseN;j<N;j++){let next=[],byPos=new Map();
 for(let s of states)for(let x of (lo[j]===hi[j]?[lo[j]]:[lo[j],hi[j]])){let p=s.p+2*x;if(!M[p])continue;let a=new Uint32Array(s.d+64),d=s.d;a[0]=x;
 for(let r=1;r<=d;r++){a[r]=apply(s.a[r-1],a[r-1]);steps++}
 while(a[d]>1&&d<j){let r=++d;if(r===a.length){let b=new Uint32Array(a.length+64);b.set(a);a=b}a[r]=apply(r-1<=s.d?s.a[r-1]:parity(j-1,r-1),a[r-1]);steps++}
 if(a[d]>1)throw Error(['fail',j,p,d]);a=a.slice(0,d+1);let C=byPos.get(p);if(!C){C=[];byPos.set(p,C)}if(!C.some(z=>z.d===d&&z.a.every((x,i)=>x===a[i]))){let z={p,d,a};C.push(z);next.push(z)}provisional=Math.max(provisional,d);
 }
 if(!next.length)throw Error(['empty',j]);peak=Math.max(peak,next.length);
 if(byPos.size===1){let d=Math.max(...next.map(s=>s.d)),v=arity.length;arity.push(next.length);let A=new Uint32Array(d+1),cache=new Map();for(let r=0;r<=d;r++){let ids=next.map(s=>r<=s.d?s.a[r]:parity(j,r));A[r]=merge(ids,v,cache)}stable=d;states=[{p:next[0].p,d,a:A}];closures++}else states=next;
 if(nodes.length>120000||memo.size>240000)gc();
 if((j+1)%65536===0||j===N-1){let d=Math.max(...states.map(s=>s.d)),v=[j+1,d,stable,provisional,states.length,peak,steps,compactions,closures];checks.push(v);notify(v)}
 }
 return {Q,N,baseN,cut,prime:P.at(-1),checks,peak,compactions,steps,pairs,closures,stable,provisional,final:Math.max(...states.map(s=>s.d)),positions:[...new Set(states.map(s=>s.p))]};
}

const Q=[3,5,13,43,47,67,193,761,1223,1409],v=onlineStream(Q,1048576,524288,134);
if(v.baseN!==524277||v.final!==146||v.provisional!==146||v.peak!==145||v.positions.join()!=="16290089")throw Error(JSON.stringify(v));console.log(v);
```

The numerical evidence gives an exact finite sequence of online renewals rather than just the final fixed-prefix seed. A proof of the infinite conjecture still needs to rule out the possibility that at some future prefix the required depth reaches its apex while the value is not binary.
