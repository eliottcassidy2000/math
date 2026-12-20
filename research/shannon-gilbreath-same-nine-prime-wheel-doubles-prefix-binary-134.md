# The same nine-prime panel doubles the certified prefix

The [unrestricted nine-test exact seed panel](https://github.com/eliottcassidy2000/math/blob/7f7a94e9d3ed66d90211ab5f458783d21478ce22/research/shannon-gilbreath-row110-optimal-nine-prime-panel-decision-diagram.md) was proved on the first 262,144 prime half-gaps. Keep **the identical nine moduli** {3,5,13,43,47,67,761,1223,1409}, but supply standard coarse bands and parity for **524,288** gaps. No exact gap readings, no supplied internal or terminal endpoint. An exact decision-diagram fold certifies every compatible tape's earlier leading wall and an entirely binary row at **134**, the first possible binary row even on the actual tape according to [Hardy's prefix scan](https://github.com/eliottcassidy2000/math/blob/9cbb62c79db07730016cb2355a399ce0e7064adb/research/hardy-gilbreath-binary-reset-first-prefix-obstructions.md). [Weil's doubled-prefix upper](https://github.com/eliottcassidy2000/math/blob/0ae549b0cf5ee527ca9fa0e4e64f990049de9efe/research/weil-gilbreath-doubled-prefix-zero-queries-binary-row134.md) used every test prime through 1597. Here just the original nine suffice at the same sharp time.

This is **renewal across a finite doubling**, not a general induction theorem. The true longer tape need not be binary or exact at row110, and no claim is made that the nine-prime panel works indefinitely.

## Compact exact symbolic fold

Use the same multiway shared-variable DAG as before. The raw wheel graph factors at singleton layers into independent path-choice blocks; a potentially nonsingleton terminal layer may simply be treated as one final block ending with any viable terminal position. Apply absolute difference pointwise to common block variables. For fixed raw parity a fully binary cell has only one possible binary value, so a row with no nonterminal decision nodes and maximum terminal height <=1 is exactly a common binary reset.

To make the larger replay fit, garbage collect the decision diagram periodically. Retain all nodes reachable from the current row by recursively copying children to a fresh unique table, then reindex root IDs. This preserves the function at every live cell exactly. Old rows are already verified for the leading-wall test and need not remain stored. Neither arithmetic pruning nor interval relaxation is introduced by this compaction.

On the doubled prefix the terminal prime is 7,754,113 (fixture only). There are 52,854 independent ambiguity blocks and 141,452 raw nonconstant cells. At depth 90 there are 352 nonconstant cells, at depth110 there are 136, at depth120 just 28, at depth130 two. All disappear and the height cap is one at 134. Seven exact table compactions keep the live table small, and 13,001,668 nonterminal pair applications are carried out.

Checkpoints (depth, nonconstant cell count, currently allocated IDs, cumulative nonterminal pair applications, largest terminal value):
```
0 141452 141670 0 74
10 192469 752735 3887879 55
20 78613 671571 8150157 47
30 38824 432401 10585380 43
40 13591 142115 11850608 40
50 7491 221577 12446969 37
60 3028 254698 12741369 34
70 1894 268398 12884007 28
80 530 273089 12948987 26
90 352 275023 12977030 24
100 150 275983 12992269 11
110 136 276255 12999080 8
120 28 276328 13001262 3
130 2 276331 13001662 1
134 0 276331 13001668 1
```
The maximum in the table refers to terminal cells only when nonconstant cells remain. The wall test uses the exact maximum including all branches at the first cell.

## Replay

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
 if(t%10===0||t>=D){stats.push([t,non,nodes.length,pairs,max]);if(t===D||t%30===0)notify([Q.length,t,non,nodes.length,pairs,max]);}
 if(non===0&&max<=1){full=t;break}if(t===D+2)break;if(t%4===0&&nodes.length>500000)gc(N-t);memo=new Map();for(let i=0;i<N-t-1;i++)b[i]=apply(a[i],a[i+1]);[a,b]=[b,a];
 }
 return {Q,N,prime:P.at(-1),blocks:blocks.length,stats,first:blocks[0]?.a,nodes:nodes.length,pairs,full,compactions};
}

const Q=[3,5,13,43,47,67,761,1223,1409],v=addWheel(Q,524288,256);
if(v.full!==134||v.blocks!==52854||v.prime!==7754113||v.compactions!==7)throw Error(JSON.stringify(v));console.log(v);
```

The raw prime sieve is used only to generate the standard observation record in the fixture. The symbolic checker never queries the raw array. This is a larger finite certificate under unchanged observations and moduli, not a proof of eventual renewal at every scale.
