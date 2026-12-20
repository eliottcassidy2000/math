# Eight million gaps: exactly two extra primes restore sharp row174

At 8,388,608 half-gaps, Euclid's [actual sharp deadline](https://github.com/eliottcassidy2000/math/blob/9bef9ff49c312fbaa488237aedb1c9789fa2ebf4/research/euclid-gilbreath-eight-million-actual-sharp-row174.md) is 174. Hadamard found [one necessary factor pair](https://github.com/eliottcassidy2000/math/blob/b9b31d19d99b9cf8e80703e70d5262caf96e4ca5/research/hadamard-gilbreath-eight-million-row174-seven-wheel-obstruction.md). The complete exact fixed-depth compiler on the seven-test panel {3,5,7,11,13,61,151} now gives **eight hot cells, eight bad cylinders, and just two independent rejection clauses**:
```
{5897,15887}
{809,151007}
```
Consequently the exact minimum augmentation is two tests, with precisely four choices:
- {809,5897}
- {5897,151007}
- {809,15887}
- {15887,151007}

In particular {809,5897} attains the sharp depth174 on the full prefix. No exact raw magnitude or endpoint read. Since the two factor pairs are disjoint and each arises from a real wheel-compatible bad cylinder, no one-prime augmentation can work. Relative to the original panel the least possible ceiling is 5897 (Hadamard's witness also makes this an unconditional lower bound under the same band model). This is a final-prefix certificate; fully online intermediate-cut augmentation remains a separate task.

Bad cells (zero-based position, bad-leaf count):
```
5417978 1
5417980 1
5417982 1
5417984 1
6957700 1
6957704 1
6957712 1
6957714 1
```
The terminal fixture prime is 148948157, and base cut is 4194302, which is two layers before the last established 4m prefix. The base row174 is binary because the prior [online lemma](https://github.com/eliottcassidy2000/math/blob/6b28dfaa7950431208804d00b186f9de588e3690/research/shannon-gilbreath-seven-test-online-four-million-sharp161-ambiguous-endpoint.md) proves row161; the singleton cut permits restricting the known base certificate. Peak block options 153, peak nodes 75803, diagonal requests 729809244, pair applications 66981465, compactions 671.

## Exact block-stream compiler

Instead of constructing the final 8m linked graph, forward stream to the next singleton layer (or final layer) and then prune only that block backward from its endpoint(s). Each possible full path factors independently into these blocks, including the final open block. Once a block closes, evaluate all its new right-ending diagonals at fixed depth d. The ordered decision diagram's variables are block options. A bad leaf sets some of those options; all unspecified options can take the actual path. Thus the union of all prime factors of composite positions within its specified block options is exactly the set of added tests that kills the bad cylinder. Equal-prime equality is allowed; no actual prime position is forbidden. Remove supersets then solve the hitting set. The base tail is reconstructed by [the singleton restart](https://github.com/eliottcassidy2000/math/blob/b01b0e328ae7d4ebe17a0cca08786d3d455bfdce/research/shannon-gilbreath-online-tail-restart-linear-space-free-base.md). Compact active variables and block payloads together when garbage collecting. The result has no whole-prefix wheel graph memory cost.

Complete replay (in code-mode notify can be replaced with console.log):
```js
function fixture(N){const limit=Math.ceil(2*N*Math.log(2*N)),S=new Uint8Array((limit>>1)+1),lo=new Uint8Array(N),hi=new Uint8Array(N);let prev=0,j=0,lastPrime=0;for(let p=3;p<limit;p+=2)if(!S[p>>1]){if(p*p<limit)for(let k=p*p;k<limit;k+=2*p)S[k>>1]=1;if(prev){let x=(p-prev)/2;if(x>255)throw Error('raw overflow');let a=x<3?x:3+4*Math.floor((x-3)/4)+((x-3)&1);lo[j]=a;hi[j]=x<3?a:a+2;if(++j===N){lastPrime=p;break}}prev=p}if(j!==N)throw Error('sieve');return {lo,hi,lastPrime}}
function fixedTail(Q,N,baseN,cut){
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

 let cur=new Uint32Array(cut+1),steps=0,closures=0,compactions=0,peakOptions=0,peakNodes=0,blockStart=baseN,blockPos=endPos,layer=[Int32Array.of(endPos)],front=[endPos],factorCache=new Map(),sets=new Map(),badCells=[],witnesses=0,empty=0;
 const maxPos=3+2*hi.reduce((s,x)=>s+x,0),primes=[],sf=new Uint8Array(Math.ceil(Math.sqrt(maxPos))+2);for(let p=2;p<sf.length;p++)if(!sf[p]){primes.push(p);for(let k=p*p;k<sf.length;k+=p)sf[k]=1}
 function factors(v,k){let key=v+','+k,z=factorCache.get(key);if(z)return z;let b=blocks[v],p=b.pos,F=new Set;for(let x of b.opts[k]){p+=2*x;let n=p,fs=[];for(let q of primes){if(q*q>n)break;if(n%q===0){fs.push(q);while(n%q===0)n/=q}}if(n>1)fs.push(n);if(fs.length>1||fs[0]!==p)for(let q of fs)F.add(q)}z=[...F];factorCache.set(key,z);return z}
 function bad(x,j,F=[]){if(x<256){if(x>1){witnesses++;let z=[...new Set(F)].sort((a,b)=>a-b);if(!z.length)empty++;let k=z.join(',');if(!sets.has(k))sets.set(k,[j,x,z]);}return}let [v,h]=nodes[x];for(let k=0;k<h.length;k++)bad(h[k],j,F.concat(factors(v,k)))}
 function gc(){let old=nodes,T=new Int32Array(old.length).fill(-1),seen=new Uint8Array(old.length),U=new Set;function mark(x){if(x<256||seen[x])return;seen[x]=1;let [v,h]=old[x];U.add(v);for(let y of h)mark(y)}for(let x of prev)mark(x);let list=[...U].sort((a,b)=>a-b),rename=new Map(list.map((x,i)=>[x,i]));arity=list.map(v=>arity[v]);blocks=list.map(v=>blocks[v]);factorCache=new Map();nodes=Array.from({length:256},()=>null);map=new Map();memo=new Map();function visit(x){if(x<256)return x;if(T[x]>=0)return T[x];let [v,h]=old[x],z=node(rename.get(v),h.map(visit));T[x]=z;return z}for(let k=0;k<=cut;k++)prev[k]=visit(prev[k]);compactions++}
 function processBlock(end){let t=end-blockStart,live=new Set(layer[t]);for(let i=t-1;i>=0;i--){let z=new Set(),j=blockStart+i;for(let p of layer[i]){if(live.has(p+2*lo[j])||live.has(p+2*hi[j]))z.add(p)}layer[i]=Int32Array.from(z);live=z}let opts=[],x=new Uint8Array(t);function dfs(i,p){if(opts.length>16384)throw Error('block path overflow');if(i===t){opts.push(x.slice());return}let j=blockStart+i;for(let a of lo[j]===hi[j]?[lo[j]]:[lo[j],hi[j]])if(layer[i+1].includes(p+2*a)){x[i]=a;dfs(i+1,p+2*a)}}dfs(0,blockPos);peakOptions=Math.max(peakOptions,opts.length);let v=arity.length;if(opts.length>1){arity.push(opts.length);blocks.push({a:blockStart,b:end,opts,pos:blockPos})}for(let j=blockStart;j<end;j++){cur[0]=opts.length===1?opts[0][j-blockStart]:node(v,opts.map(x=>x[j-blockStart]));for(let r=1;r<=cut;r++){cur[r]=apply(prev[r-1],cur[r-1]);steps++}if(cur[cut]>1){let old=witnesses;bad(cur[cut],j);badCells.push([j-cut,witnesses-old]);}let tmp=prev;prev=cur;cur=tmp;}peakNodes=Math.max(peakNodes,nodes.length);if(nodes.length>120000||memo.size>240000||arity.length>512)gc();closures++}
 for(let j=baseN;j<N;j++){front=next(front,j);if(!front.length)throw Error('empty');layer.push(Int32Array.from(front));if(front.length===1||j===N-1){processBlock(j+1);blockStart=j+1;blockPos=front[0];layer=[Int32Array.of(blockPos)]}if((j+1)%65536===0)notify([j+1,badCells.length,witnesses,sets.size,steps,peakOptions,compactions,closures])}
 let clauses=[...sets.values()].map(x=>x[2]);clauses.sort((a,b)=>a.length-b.length);let minimal=[];for(let L of clauses)if(!minimal.some(K=>K.every(x=>L.includes(x))))minimal.push(L);
 let best=Infinity,panels=new Set();function cover(A,S){if(!A.length){if(S.length<best){best=S.length;panels.clear()}if(S.length===best)panels.add(S.slice().sort((a,b)=>a-b).join(','));return}if(S.length>=best)return;let L=A.reduce((a,b)=>a.length<=b.length?a:b);for(let p of L)cover(A.filter(x=>!x.includes(p)),[...S,p])}if(!empty)cover(minimal,[]);
 return {Q,N,baseN,cut,start,prime:lastPrime,positions:front,badCells,witnesses,empty,distinct:sets.size,minimal,best:empty?null:best,panels:[...panels].map(s=>s.split(',').map(Number)),examples:minimal.map(L=>sets.get(L.join(','))),steps,pairs,peakNodes,peakOptions,compactions,closures};
}

const r=fixedTail([3,5,7,11,13,61,151],8388608,4194304,174);
if(r.best!==2||r.witnesses!==8||r.badCells.length!==8||JSON.stringify(r.minimal)!==JSON.stringify([[5897,15887],[809,151007]]))throw Error(JSON.stringify(r));
console.log(r);
```
This is a finite exact proof of the augmented coarse seed, not a proof of the infinite Gilbreath conjecture.
