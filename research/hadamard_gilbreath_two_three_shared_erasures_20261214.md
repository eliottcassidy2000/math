# Exact protection against two or three shared offset erasures

Retain the five mandatory prime tests unconditionally, as in the [one-erasure analysis](https://github.com/eliottcassidy2000/math/commit/05d4b5793aa02365fd28a23dd7a819922da633a9), at depth 42 and with at most one hot raw digit. Up to E otherwise unprotected offsets may be hidden **jointly** from the optional tests. The fold continues to see the original input gaps.

**Exact frontier.** Entries are minimum numbers of protected slots, for the stated optional-bank cardinality. Extra primes cannot improve the three-prime column.

| Raw cap | Shared erasures | 1 optional prime | 2 optional primes | 3 optional primes |
|---|---:|---:|---:|---:|
| 11 | 2 | 22 | 10 | 4 |
| 11 | 3 | 23 | 20 | 18 |
| 12 | 2 | 25 | 18 | 10 |
| 12 | 3 | 27 | 25 | 23 |

The one-prime bank is {13}, the two-prime bank is {13,17}, and the three-prime bank is {13,17,23}. At cap 12 and E=3, {13,23} ties the two-prime optimum. There are respectively 4,49,9,4 optimal slot sets in the three-prime column (rows in the displayed order). At cap 12 and E=2 one optimum is {0,1,6,17,18,22,25,26,41,42}.

## Why this is a hypergraph, not separate erasure bills

On a bad word passing all mandatory tests, an optional prime already missing a class is irrelevant. For an optional prime that sees every class, blinding its test requires deleting the **entire** set of slots in some one residue class. Choose one class for each active veto and take the union. Any union of size at most E can be a shared blind set, and conversely any shared evasion contains such a union. Thus form the clutter of inclusion-minimal unions from all candidate words. A protection set works exactly when it meets every hyperedge. A bank with an intact bad word has the empty edge and cannot certify.

At E=2 this is literally a vertex-cover problem after compulsory singletons. In the cap-12 three-prime bank, singleton slots 18 and 25 are forced; the residual graph contains the eight disjoint edges (17,36),(3,42),(22,37),(41,43),(6,21),(26,34),(1,31),(0,2). Along with the displayed cover this certifies ten. This graph is not bipartite (17,26,36 form a triangle), so no general bipartite reduction was assumed. At E=3 the full hypergraph matters. The proof branches on a smallest remaining hyperedge and prunes only by a disjoint-edge lower bound, deduplicating visited protection masks. The [atlas's one-erasure card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-marked-prime-comparisons/one-hot-optional-erasure-protection.md) is the singleton case.

This is an observation theorem for bounded admissible words, not a statement about consecutive primes. Replay retains all candidate tests (no prime above 43 can exhaust 44 offsets); beyond 13,17,23 only 31 ever vetoes a word passing the five mandatory tests, so 16 optional banks suffice to search.

```js
function scan(H,K,D,P,onHit=()=>{}){
 const W=D+1, side=()=>Array.from({length:W+1},()=>new Uint8Array(W+1)),L=side(),R=side();
 const M=Array.from({length:W+1},()=>new Int32Array(P.length)),E=Array.from({length:W+1},()=>new Uint8Array(P.length)),mask=P.map(p=>(1<<p)-1);
 const hist=new Uint32Array(W);let visits=0;
 function dfs(w,txt,hot){
 visits++;hist[w-1]++;
 if(w>=43)onHit(txt);
 if(w===W)return;
 for(let g=0;g<=H;g++){
  const h=hot+Number(g>=4);if(h>K)continue;
  for(let dir=0;dir<2;dir++){
   if(dir&&w<5)continue;
   const de=dir?L:R, other=dir?R:L, t=de[w+1],src=de[w];t[0]=g;
   for(let j=0;j<w;j++)t[j+1]=Math.abs(t[j]-src[j]);
   if(w>=4&&(t[w]<2||(dir&&t[w-1]>=2)))continue;
   let ok=true;
   for(let j=0;j<P.length;j++){
    const p=P[j],s=(g+1)%p,e=(E[w][j]+s)%p,b=M[w][j];
    const m=dir?((((b<<s)|(b>>>(p-s)))&mask[j])|1):(b|(1<<e));
    if(m===mask[j]){ok=false;break;}
    E[w+1][j]=e;M[w+1][j]=m;
   }
   if(!ok)continue;
   other[w+1].set(other[w].subarray(0,w));other[w+1][w]=t[w];
   dfs(w+1,dir?g.toString(16)+txt:txt+g.toString(16),h);
  }
 }
 }
 for(let g=0;g<=H;g++){
 L[1][0]=R[1][0]=g;
 for(let j=0;j<P.length;j++){const e=(g+1)%P[j];M[1][j]=1|(1<<e);E[1][j]=e;}
 dfs(1,g.toString(16),Number(g>=4));
 }
 return {visits,hist:[...hist]};
}


const pc=z=>{let c=0;while(z){z&=z-1n;c++;}return c;};
const opt=(records,bank,e)=>{let edges=new Set();for(const R of records){const Q=R.filter(([p])=>bank.includes(p));if(!Q.length)return null;let F=[0n];for(const [p,d] of Q){const H=new Set();for(const z of F)for(const x of d){const u=z|x;if(pc(u)<=e)H.add(u);}F=[...H];}for(const z of F)edges.add(z);}
const s=[...edges].sort((a,b)=>pc(a)-pc(b)),H=[];for(const x of s)if(!H.some(y=>(x&y)===y))H.push(x);
let best=45,mark=0n,count=0,nodes=0;const visit=new Set();
function go(L,m,c){nodes++;if(c>best||visit.has(m))return;visit.add(m);if(!L.length){if(c<best){best=c;mark=m;count=0;}count++;return;}
let pack=0,used=0n;for(const x of L)if(!(x&used)){used|=x;pack++;}if(c+pack>best)return;
let x=L[0];while(x){const v=x&-x;x-=v;go(L.filter(u=>!(u&v)),m|v,c+1);}}
go(H,0n,0);return {best,mark,mask:Array.from({length:44},(_,i)=>i).filter(i=>mark&(1n<<BigInt(i))),count,nodes,edges:H.length};};
const W=[], hard=[3,5,7,11,19], P=[13,17,23,29,31,37,41,43], B=[13,17,23,31];
scan(12,1,42,hard,w=>W.push(w));
if(W.length!==104)throw Error("census");
const A=W.map(w=>{let s=[0];for(const g of w)s.push(s.at(-1)+1+parseInt(g,16));return P.flatMap(p=>{let d=Array(p).fill(0n);s.forEach((x,i)=>d[x%p]|=1n<<BigInt(i));return d.every(Boolean)?[[p,d]]:[];});});
if(A.some(R=>R.some(([p])=>!B.includes(p))))throw Error("optional bank");
const target=[[11,2,[[[13],22,234],[[13,17],10,36],[[13,17,23],4,4]]],[11,3,[[[13],23,24],[[13,17],20,96],[[13,17,23],18,49]]],[12,2,[[[13],25,8],[[13,17],18,25],[[13,17,23],10,9]]],[12,3,[[[13],27,24],[[13,17],25,8],[[13,23],25,4],[[13,17,23],23,4]]]];
const got=[];
for(const cap of [11,12])for(const e of [2,3]){
 const R=A.filter((_,i)=>cap===12||!W[i].includes("c")), F=[];
 for(let b=1;b<16;b++){
  const bank=B.filter((_,i)=>b>>i&1), z=opt(R,bank,e);if(z)F.push({bank,n:bank.length,...z});
 }
 got.push([cap,e,F.filter(a=>!F.some(b=>b.n<=a.n&&b.best<=a.best&&(b.n<a.n||b.best<a.best))).map(z=>[z.bank,z.best,z.count])]);
}
if(JSON.stringify(got)!==JSON.stringify(target))throw Error("frontier");
console.log(got);
```
