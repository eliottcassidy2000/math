# The lower-ceiling ten-test panel also certifies the doubled prefix

The [nine-prime unchanged-panel doubling](https://github.com/eliottcassidy2000/math/blob/72e13fafadbc56af496aebe139267324c7b8b843/research/shannon-gilbreath-same-nine-prime-wheel-doubles-prefix-binary-134.md) uses maximum test prime 1409. The other optimal corner on the original 262,144 inputs also survives doubling without modification. For the first **524,288** half-gaps, the fixed panel

    {3,5,7,13,17,47,67,71,761,1223}

forces the common binary row **134** and preserves the earlier wall. The linked algorithm receives only standard bands/parities and initial prime 3, without any exact magnitude or checkpoint. The same sharp deadline 134 on the true tape is documented in the linked nine-test result. This does not claim that either panel is Pareto-optimal for the *larger* problem.

Exact replay using the same shared-variable decision diagram gives:

| | Nine tests to 1409 | Ten tests to 1223 |
|---|---:|---:|
| independent ambiguous blocks | 52,854 | **41,710** |
| nonconstant cells at row 0 | 141,452 | **99,959** |
| nonconstant cells at row 130 | **2** | 6 |
| binary common deadline | 134 | 134 |
| nonterminal pair applications | 13,001,668 | **7,804,606** |

The two panels are not nested. Fewer live raw uncertainties in the ten-test wheel do not imply fewer surviving ambiguities at each later depth. The ten-test run uses five exact garbage collections, compared with seven in the nine-test replay.

## Exact replay

This is the archived shared-variable verifier with its moduli switched and progress notifications removed. Each absolute difference is applied to functions on the same block variables. Compaction merely copies live functions and does not alter the candidate set.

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
 if(t%10===0||t>=D){stats.push([t,non,nodes.length,pairs,max]);}
 if(non===0&&max<=1){full=t;break}if(t===D+2)break;if(t%4===0&&nodes.length>500000)gc(N-t);memo=new Map();for(let i=0;i<N-t-1;i++)b[i]=apply(a[i],a[i+1]);[a,b]=[b,a];
 }
 return {Q,N,prime:P.at(-1),blocks:blocks.length,stats,first:blocks[0]?.a,nodes:nodes.length,pairs,full,compactions};
}

const Q=[3,5,7,13,17,47,67,71,761,1223],v=addWheel(Q,524288,153);
if(v.full!==134||v.blocks!==41710||v.prime!==7754113||v.compactions!==5||v.pairs!==7804606)throw Error(v);
console.log(v);
```

This certifies the second finite scale with the lower ceiling, not indefinite renewal.

## Next doubling: 1,048,576 gaps

The identical panel also passes the full exact row-wise replay at **1,048,576** half-gaps, ending at fixture prime 16,290,089. The entire leading wall passes and the first common binary row is **158**, matching the [nine-test panel](https://github.com/eliottcassidy2000/math/blob/84a84b3705543626cb8f8a0f6fed2fbccd4742ce/research/shannon-gilbreath-streaming-nine-wheel-renewal-million-gaps-158.md). Call `addWheel(Q,1048576,180)`. The replay gives 84,920 independent blocks, 204,217 nonconstant raw inputs, 66 nonconstant cells at row 120, eight at row 140, two at row 150, seven compactions and 17,887,335 nonterminal pair operations. As at the preceding scale, this is finite and uses no exact height or endpoint observations.
