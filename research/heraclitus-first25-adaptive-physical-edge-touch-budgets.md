# Adaptive size-25 XOR queries with bounded physical-edge touches

The [fixed physical-fanout budgets](https://github.com/eliottcassidy2000/abstract-structures/blob/b037dee98a935cf73d8a27e28827465b0afcdb9a/abstract-concepts/first25-square-sum-local-xor-physical-edge-fanout.md) cap the number of reads touching a given edge. The earlier [adaptive two-edge queries](https://github.com/eliottcassidy2000/math/blob/16eccf70e9e19e36625e3e9ffeb6aed6e57beaca/research/heraclitus-first25-square-sum-path-two-edge-xor-fault-budgets.md#feedback-removes-the-locality-penalty-without-rereads) did not repeat a query but could reuse one edge in several different queries. With a physical-edge cap **per execution branch**, the exact budgets are:

| touches allowed per physical edge | clean | one erasure | one wrong bit |
|---|---:|---:|---:|
| 1 | 4 | 5 | impossible |
| 2 | 4 | 5 | 7 |

The new five-read tree touches each physical edge at most once, including an erased query. The seven-read tree touches each at most twice and does not repeat a query. They are adaptive certificates, not fixed banks.

## Lower bounds

There are ten possible paths. Four reads are required even with no faults. If the adversary erases the first query, at least four additional reads are required. For one lie, pad the tree to its worst-case depth k. Every path must have k+1 distinct transcripts, one for each possible lie position or no lie; transcript sets for different paths are disjoint. At depth six, 70 exceeds 64.

Under the one-touch rule no adaptive tree can correct one lie. Choose the two actual paths 0 and 2 from the canonical traversal below; their physical edge sets differ in exactly two edges. Along the transcript the adversary is constructing, at most two queries can have different true answers on those paths, because each such query must touch one of the two differing edges and neither may be reused. Answer identically on equal queries; at the first disagreement use the first path's true answer, and at the second use the second path's true answer. This common transcript has at most one lie relative to each path, regardless of which queries it induces. Adaptivity does not evade the obstruction.

## Exact trees and replay

The trees use at most two variable edges per query. On each branch their physical masks must satisfy the cap independently of the fault. Signatures may be complemented to normalize the answer on path zero. Empty terminal nodes are accepted only if at most one candidate remains.

```js
const G=(a,b)=>b?G(b,a%b):a, E=[], A=Array.from({length:26},()=>[]);
for(let b=2;b<=25;b++)for(let a=1;a<b;a++)if([4,9,16,25,36,49].includes(a+b)){
 const i=E.length;E.push([a,b,G(a,b)]);A[a].push([b,i]);A[b].push([a,i]);
}
const paths=[];
function dfs(x,S,F,d){
 if(d===25){paths.push(F);return;}
 for(const [y,i] of A[x])if(!(S&(1<<y)))dfs(y,S|(1<<y),F|(1n<<BigInt(i)),d+1);
}
dfs(18,1<<18,0n,1);
if(paths.length!==10)throw Error("paths");
const ix=E.map((e,i)=>i).filter(i=>new Set(paths.map(f=>f>>BigInt(i)&1n)).size>1);
const word=f=>ix.reduce((a,i,j)=>a|(Number(f>>BigInt(i)&1n)<<j),0);
const W=paths.map(word),P=[];
for(let i=0;i<W.length;i++)for(let j=0;j<i;j++)P.push([i,j,W[i]^W[j]]);
const pc=x=>{let k=0;for(;x;x&=x-1)k++;return k};


const erase=[1,112,[6,1000,[520,862,[],[],[16400,40,[],[],[]]],[],[72,1006,[528,168,[],[],[]],[],[]]],[2,1016,[1028,400,[520,862,[],[],[8208,136,[],[],[]]],[24,1014,[],[],[288,518,[],[],[]]],[272,496,[520,862,[],[],[]],[32776,902,[],[],[]],[]]],[12,1006,[2064,1010,[],[],[4128,4,[],[],[]]],[],[48,1014,[2112,1002,[],[],[]],[],[]]],[132,1000,[1032,638,[16,8,[],[],[]],[528,168,[],[],[]],[]],[8,1022,[2064,1010,[],[],[]],[],[]],[]]],[2,1016,[516,176,[72,1006,[1040,392,[],[],[]],[],[]],[32776,902,[272,496,[],[],[]],[16,8,[],[],[]],[]],[]],[12,1006,[2064,1010,[],[],[]],[],[]],[]]];
const lie=[1025,496,[1,112,[1028,400,[4,16,[],[512,160,[8192,128,[],[]],[64,16,[],[32768,120,[],[]]]]],[512,160,[16384,32,[],[514,856,[],[]]],[516,176,[64,16,[],[16384,32,[],[]]],[]]]],[1024,384,[512,160,[8192,128,[],[514,856,[],[]]],[8192,128,[514,856,[],[]],[]]],[514,856,[32768,120,[4,16,[],[16,8,[],[]]],[256,504,[],[]]],[2,1016,[8192,128,[],[]],[8,1022,[2048,1018,[],[]],[]]]]]],[2,1016,[260,488,[272,496,[1,112,[512,160,[],[]],[16,8,[],[512,160,[],[]]]],[16,8,[],[32768,120,[],[]]]],[3,904,[16,8,[256,504,[],[]],[]],[128,1016,[4,16,[],[]],[8,1022,[2048,1018,[],[]],[]]]]],[2048,1018,[10,6,[4096,1018,[],[2049,906,[],[]]],[128,1016,[16,8,[],[]],[8,1022,[],[]]]],[8,1022,[2056,4,[],[32,1022,[4096,1018,[],[]],[]]],[32,1022,[9,910,[],[]],[]]]]]];
if(pc(W[0]^W[2])!==2)throw Error("hard pair");
function verify(T,k,mode,a=1023,b=0,unused=1,U=0,V=0,seen=new Set()){
 if(!T.length){if(pc(a|b)>1)throw Error("ambiguous leaf");return}
 const [q,w,yes,no,skip]=T;
 if(!k||!q||pc(q)>2||seen.has(q)||q&(mode==="lie"?V:U))throw Error("touch");
 let bits=W.reduce((s,x,i)=>s|((pc(x&q)%2)<<i),0);if(bits&1)bits^=1023;
 if(bits!==w)throw Error("signature");
 const u=U|q,v=V|(U&q),S=new Set([...seen,q]);
 if(mode==="lie"){
  verify(yes,k-1,mode,a&w,(b&w)|(a&~w),unused,u,v,S);
  verify(no,k-1,mode,a&~w,(b&~w)|(a&w),unused,u,v,S);
 }else{
  verify(yes,k-1,mode,a&w,0,unused,u,v,S);
  verify(no,k-1,mode,a&~w,0,unused,u,v,S);
  if(unused)verify(skip,k-1,mode,a,0,0,u,v,S);
 }
}
verify(erase,5,"erase");verify(lie,7,"lie");
```
