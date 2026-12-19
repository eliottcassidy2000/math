# Exact prepared-pool costs for fastest noiseless adaptive decoding

[Euler's fixed-pool comparison](https://github.com/eliottcassidy2000/math/blob/0da99a918e0ff5d04023bfff29f3ae50bba169d4/research/euler-cap-twelve-noiseless-adaptive-pool-tradeoff.md) shows that one specified minimum ten-site pool misses both unconstrained adaptive deadlines. Across **all** pools the tradeoff is asymmetric:

| Task | Fastest worst-case query depth | Smallest prepared pool achieving it |
|---|---:|---:|
| Known starting phase, recover shape | 5 | **11** |
| Unknown starting phase, recover both shape and phase | 6 | **10** |

The six-query lower bound with unknown phase holds even for recovering only the shape. After the first answer all 32 shapes remain possible, since each appears in both phases. At least five further answers are required in the worst case.

## Witness pools and why the unknown-phase case differs

A known-phase pool that permits depth five is

    57, 31, 132, 11, 156, 149, 26, 107, 69, 95, 65

An unknown-phase pool that permits depth six is

    57, 31, 132, 11, 156, 149, 23, 107, 69, 95

Start the latter with coordinate 23. Its observed bit determines the phase *conditional on each candidate shape*, so for the remaining five decisions the competing words are precisely the shapes read in relative coordinates b_j+b_23. The first reply value only flips all subsequent answers relative to these readings and does not change the optimal tree. The same ten-site pool is not required to have a depth-five decision tree using the original known-phase coordinates. Its advantage is a physically measured reference that changes which cuts bisect the candidate set.

## How to exclude every known-phase ten-site pool

The [sharp ten-site direct-read proof](https://github.com/eliottcassidy2000/math/blob/c8a41e3731cf0e7ba01388d702f10b61b0ac1f61/research/gilbreath-cap-twelve-unconditional-label-cost-and-ten-site-footprint.md) gives nine disjoint required supports plus a four-constraint core that makes choosing exactly one from each impossible. Any ten-site separating bank therefore consists of one choice from each of the nine domains and one additional site from the union of the four core supports. A site elsewhere cannot repair any of those four constraints. When searching, replace sites inducing equal or complementary normalized trace columns by a single representative within each domain and among the possible extras. Equal or complementary columns hit precisely the same pair-difference constraints, and their query splits differ at most by swapping the two answer labels.

Enumerate such choices with the pair-difference hitting requirement. At each partial choice, if an outstanding pair has only one remaining viable domain, restrict that domain to sites hitting the pair. After merging equivalent full banks this leaves 144 candidates. With 32 shapes and a depth-five target, every query must bisect its live set exactly. A split that gives two solvable half-sets suffices, and a split that is constant on the surviving set never needs to be considered. Exact recursion excludes every one of the 144 banks. The exhibited eleven-site pool supplies the matching upper bound.

## Replay

Begin with A from the cap-twelve wheel census.

~~~js
const W=[...A.values()];
const P=W.flatMap((u,i)=>W.slice(0,i).map(v=>u.flatMap((x,j)=>((x^v[j])>>1)&1?[j]:[])));
const S=[...new Set(P.map(s=>s.join()))].map(s=>s.split(",").map(Number));
const D0=[[30,31,32],[132,133,134],[6,8,11,12],[15,16,17,18,19,20,21,22,23,24,25,26],[37,39,43,46,48,49,51,54,55,56,57,59,60,61,62,64,65,68,69],[70,71,73,74,76,78,79,81,82,84,86,87,88,90,93,95,97],[152,153,156,158],[138,139,140,141,142,143,144,145,146,147,148,149],[100,103,105,107,108,110,111,112,114,115,116,119,121,122,124,125,126,128,129]], Q=[[37,39,43,46,48,49,51,54,55,56,57,59,60,61,62,64,65,67,68],[69,70,72,73,75,77,78,80,81,83,85,86,87,89,92,94,96],[57,58,60,62,65,95,96],[35,36,38,39,40,42,43,45,48,49,50,52,53,54,95,96]];
const J=[57,31,132,11,156,149,26,107,69,95,65], K=[57,31,132,11,156,149,23,107,69,95], pivot=23;
const occurrences=new Set(S.map(s=>s.join()));
if(W.length!==32||new Set(D0.flat()).size!==D0.flat().length||
   !D0.concat(Q).every(s=>occurrences.has(s.join())))throw Error("wrong source");
const V=Array.from({length:165},(_,j)=>W.reduce((s,w,i)=>s|(((w[j]>>1)&1)<<i),0));
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const norm=m=>m&1?~m:m;
const D=D0.map(d=>[...new Map(d.map(x=>[norm(V[x]),x])).values()]);
const core=[...new Set(Q.flat())];
const extras=[...new Set(core.map(x=>norm(V[x])))].map(m=>core.find(i=>norm(V[i])===m));
const slopes=S.map(s=>D.map(d=>d.reduce((m,x,i)=>m|(s.includes(x)?1<<i:0),0)));
const rowS=S.map(s=>new Set(s));
function splitTree(bank,base=null){
 const positions=bank.filter(j=>j!==base), C=positions.map(j=>[j,norm(V[j]^(base===null?0:V[base]))]);
 const memo=new Map();
 function go(w){
  if(pc(w)<=1)return -1;
  if(memo.has(w))return memo.get(w);
  const n=pc(w)>>1, seen=new Set();
  for(const [j,m] of C){
   const a=w&m,b=w^a;if(pc(a)!==n||seen.has(a)||seen.has(b))continue;
   seen.add(a);const l=go(a);if(l===false)continue;
   const r=go(b);if(r!==false){const t=[j,l,r];memo.set(w,t);return t;}
  }
  memo.set(w,false);return false;
 }
 return go(-1);
}
const cache=new Set();
function rec(A,B,unused){
 if(!unused){
  const key=B.map(j=>norm(V[j])).sort((a,b)=>a-b).join();
  if(cache.has(key))return;cache.add(key);
  if(splitTree(B)!==false)throw Error("fast known-phase ten-site pool");
  return;
 }
 const p=D.map((d,i)=>(unused>>i&1)?(1<<d.length)-1:0);
 for(const s of A){
  const a=slopes[s];let j=-1;
  for(let i=0;i<p.length;i++)if(a[i]&p[i]){if(j>=0){j=-2;break;}j=i;}
  if(j===-1)return;if(j>=0)p[j]&=a[j];
 }
 let j=-1,z=100;
 for(let i=0;i<p.length;i++)if(unused>>i&1){
  const k=pc(p[i]);if(!k)return;
  if(k<z){z=k;j=i;}
 }
 for(let z=0;z<D[j].length;z++)if(p[j]>>z&1)
   rec(A.filter(i=>!(slopes[i][j]>>z&1)),[...B,D[j][z]],unused^(1<<j));
}
for(let x of extras)rec(rowS.flatMap((s,i)=>s.has(x)?[]:[i]),[x],511);
if(cache.size!==144||splitTree(J)===false||splitTree(K,pivot)===false)
 throw Error("prepared pool census or witness");
~~~

This is a noiseless finite-template result. It does not assert that 164-gap consecutive-prime runs have been realized or say anything about the full Rule 30 prize.
