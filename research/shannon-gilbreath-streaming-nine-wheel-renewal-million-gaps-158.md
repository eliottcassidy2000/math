# Streaming exact symbolic renewal to 1,048,576 half-gaps

Starting with the [same nine-prime 524,288-gap certificate](https://github.com/eliottcassidy2000/math/blob/72e13fafadbc56af496aebe139267324c7b8b843/research/shannon-gilbreath-same-nine-prime-wheel-doubles-prefix-binary-134.md) at depth134, retain the original test panel {3,5,13,43,47,67,761,1223,1409}. Provide the additional standard coarse bands and parities through **1,048,576** prime half-gaps. The exact wheel-compatible symbolic streamer renews the rooted certificate after every appended raw gap. At the final prefix the whole row is binary at **158**, on every compatible completion. No exact raw height or endpoint is read. The actual reference prefix ends at prime 16,290,089; the actual tape is fully binary earlier, at depth146, so 158 is a finite universal deadline for this wheel, not an actual-height optimum.

## Why a single old diagonal is sufficient

For a fixed final wheel graph, raw gap values are exact functions on independent subpath variables between singleton layers, as in the decision-diagram proof. Restrict any compatible path to an earlier prefix: it is a compatible path for that prefix, because no future constraint creates a new earlier possibility. This remains true if a final subpath variable spans the earlier boundary; the earlier reset proof holds on every restriction of the final choice.

Suppose a prefix of length j has a certified common binary row at depth d. When one more raw gap is appended, every cell at depth d except the new rightmost one is unchanged; only the right-ending diagonal is new. Compute the new diagonal recursively by pointwise absolute differences of the previous right-ending diagonal and the preceding entry of the new one. Unlike the interval-envelope method, there is no need to store a second old diagonal: the full exact shared-variable decision diagram preserves every correlation.

If the new cell at depth d is binary, the reset remains d. Otherwise continue down that one diagonal to its first binary cell; all earlier cells are binary already at every greater depth. When the previous right-ending diagonal is needed past its old recorded reset, its value is uniquely determined by the raw parity and Lucas's submask XOR. The new whole row is therefore binary at the first successful depth. Because the raw normalized parity is fixed, a nonconstant diagram cannot represent only binary values. Testing whether the diagram is a terminal ID 0 or 1 is exactly the necessary test.

Every prefix after the certified base now has a binary row before or at its last apex, so the normalized leading cell at its final depth is binary. The old rooted wall from the 524,288 prefix and the identity |1−2x|=1 for binary x prove the leading prime-2 wall for all the new depths. No assumption of binary cooling outside the measured inputs is used.

## Streaming replay

The streamer reconstructs only the final 135 raw cells of the old prefix to seed the right diagonal, using the full larger wheel graph (so any boundary-spanning choice is handled in the same representation). Then it retains only two length-d diagonal arrays, the raw wheel-path data, and a shared decision table. Garbage collection is exact, retaining only the nodes reachable from the previous diagonal. Future raw-gap functions are created from the stored path variable on demand. This costs O(Nd) elementary symbolic pair requests in the fixed prefix, with the complexity of each pair depending on its live decision diagram; it is not a uniform upper bound on all prime tapes.

Checkpoints:
```
prefix N, reset d, binary width, fixture last prime, reset increases, pair requests, compactions, nontrivial apply calls
589824 134 589690 8797051 0 8781824 5 1373406
655360 134 655226 9850171 0 17563648 11 2751478
720896 134 720762 10909033 0 26345472 16 4060770
786432 158 786274 11973509 10 36392360 23 5521161
851968 158 851810 13044853 10 46747048 28 6917975
917504 158 917346 14122139 10 57101736 34 8328480
983040 158 982882 15204571 10 67456424 40 9724547
1048576 158 1048418 16290089 10 77811112 46 11257962
```

Only ten increases occur over the additional 524,288 appends. The reset remains 134 through 720,896 gaps, rises to 158 by 786,432, and remains there through 1,048,576. It is a finite moving-reset certificate, not a proof that the reset grows sublinearly for all N.

```js
function fixture(N){let S=new Uint8Array(Math.ceil(2*N*Math.log(2*N))),P=[];for(let p=2;p<S.length&&P.length<N+2;p++)if(!S[p]){P.push(p);for(let k=p*p;k<S.length;k+=p)S[k]=1}if(P.length!==N+2)throw Error("sieve");const raw=Uint8Array.from({length:N},(_,i)=>(P[i+2]-P[i+1])/2),lo=raw.map(x=>x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1)),hi=lo.map(x=>x<3?x:x+2);return {P,raw,lo,hi};}
function streamWheel(Q,N,baseN=524288,cut=134){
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
 let checks=[];
 for(let j=baseN;j<N;j++){cur[0]=source(j);for(let r=1;r<=d;r++){cur[r]=apply(prev[r-1],cur[r-1]);steps++}
 let old=d;while(cur[d]>1&&d<j){if(d>=4094)throw Error('depth cap');let r=++d;if(r-1>old)prev[r-1]=parity(j-1,r-1);cur[r]=apply(prev[r-1],cur[r-1]);steps++}
 if(cur[d]>1)throw Error(['reset',j,d]);if(d>old)raise++;
 [prev,cur]=[cur,prev];if(nodes.length>120000||memo.size>240000)gc();
 if((j+1)%65536===0||j===N-1){let v=[j+1,d,j+1-d,P[j+2],raise,steps,compactions,pairs];checks.push(v);notify(v)}
 }
 return {Q,N,baseN,cut,prime:P.at(-1),blocks:blocks.length,checks,d,raise,compactions,steps,pairs};
}

let Q=[3,5,13,43,47,67,761,1223,1409],v=streamWheel(Q,1048576,524288,134);
if(v.d!==158||v.prime!==16290089||v.raise!==10||v.compactions!==46)throw Error(JSON.stringify(v));console.log(v);
```

The prime sieve in the fixture generates the supplied bands/parities; the checker does not consult the true values of the hidden magnitudes or an endpoint observation.
