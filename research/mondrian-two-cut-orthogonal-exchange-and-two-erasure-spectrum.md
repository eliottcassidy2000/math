# Orthogonal cut exchange: no bank enumeration for one erased Mondrian tile

This answers [the fallback exchange question](https://github.com/eliottcassidy2000/math/blob/680ae61855e871d04088594dc07937e79db13b7b/research/mondrian-geometric-adaptive-one-erasure-clean-plus-one.md). The model is certification of the published positive integer tiling at the stated area cap, with flagged erasures and distinct physical reads. In the nearby range, use [the two clipped cut graphs](https://github.com/eliottcassidy2000/math/blob/6f659512e4fc5a44f1088f74d6f04a55b87a15bf/research/mondrian-geometric-read-budgets-by-two-cut-graphs.md); in the high-residue model use [the two terminal-identified graphs](https://github.com/eliottcassidy2000/abstract-structures/blob/11724ed80d8235211961fbcf53540d736492a839/research/mondrian-24-sparse-residue-reads-versus-directed-certificates.md).

## A general rank exchange lemma

Let U and V be two binary cut subspaces on the same labels and assume U⊥V. A clean bank B has injective restriction on each subspace. If F⊆B was erased and neither space has a nonzero vector supported in F, there is a repair of size **at most |F|** using only labels outside B. This holds for **every** clean bank, not just one chosen from an enumerated list.

Take the residual subspaces vanishing on B∖F, of dimensions a,b. They inject into F, so write their basis-row matrices there as X_F,Y_F with full row rank. They also inject into the complement C of B, since any kernel there would be supported in F. Global orthogonality gives X_C Y_Cᵀ=X_F Y_Fᵀ in characteristic two. The latter product has rank at least a+b−|F|, by Sylvester's inequality. Take a nonzero minor of that size when positive. Cauchy–Binet gives a same-label set of that size independent on both axes. Extend it separately to full-rank column sets in C, using either elementary matroid intersection or rank tests on the two matrices. The union has size at most |F| and is the desired repair. When a+b≤|F| the two separate extensions suffice without a shared set. A nonzero cut supported in F would make repair impossible even with all other labels.

For a single erased bridge, this has a short cut proof. If deleting e disconnects both bank graphs, take their two fundamental cuts. Each meets B just in e; their intersection has even cardinality by orthogonality, so it contains a common replacement outside B. If only one graph disconnects, any additional label of its cut works. For the published picture the full terminal-identified cut spaces are orthogonal by the cut–flow identity for the actual labeled dual graphs, and clipping merely restricts them. Their nonzero cuts all have at least three labels, checkable on the two full graphs. This gives the one-erasure clean+1 result in **any order on any minimum bank**, including every nearby cap and the uncapped high-residue model.

## Two adaptive erasures: tight general bracket and the exact nearby spectrum

Let r be the clean optimum. If both erasures are spent in the initial bank, the lemma repairs in at most two more reads. If just one was spent there, try its single-label replacement. If *that* is erased, each residual axis has dimension at most one, and can be audited independently with at most one more report, since no cut of either axis is contained in the two erased labels. Thus **r+2 to r+3** is the general bracket for two erasures in these cut models. The lower bound is two immediate erasures followed by the clean lower bound. The distinction between erasures confined to the initial bank and erasures allowed during repairs is essential.

For the nearby geometry the exact spectrum is:

| First cap | Clean r | Two adaptive erasures |
|---:|---:|---:|
| 3465 | 1 | 3 |
| 3960 | 2 | 4 |
| 4200 | 2 | 5 |
| 4608 | 2 | 5 |
| 4620 | 3 | 6 |
| 4800 | 4 | 7 |
| 4950 | 5 | 8 |
| 5040 | 6 | 8 |
| 5280 | 7 | 9 |
| 5376 | 7 | 9 |
| 5600 | 8 | 10 |
| 5632 | 8 | 11 |
| 5760 | 9 | 11 |
| 5775–5986 | 9 | 11 |

At the top cap this is **11 adaptive versus 19 fixed**: two flagged erasures require fixed distance three, exactly the same fixed distance as one wrong report. A clean-transcript order attaining 11 is 6,9,14,10,11,15,16,19,20; the next query off that transcript is obtained by the replay. No exact uncapped two-adaptive optimum is claimed.

For exactness of the recursion below, only the accepting transcript with matching seen values matters; reject on a mismatch. With r+2 probes promised, after reaching r matching values the bank must already certify: otherwise the adversary erases the next remaining probes and prevents a certificate by the budget. This holds on every prefix with fewer than two erasures used too. Thus the state consists of known successes S, erased labels F, and the minimum clean banks containing S and disjoint from F. A query must allow both extensions until two erasures are spent. If any label outside S belongs to *all* surviving banks, it is a fatal mandatory future query while an erasure remains. After two erasures are spent, any compatible bank completes cleanly. This yields both upper schedules and lower certificates at the six r+3 caps.

## Exact replay

~~~js
const S=[[[[0,1],[1,2],[2,13],[2,4],[4,13],[4,5],[5,13],[5,7],[7,12],[12,13],[7,11],[11,12],[7,10],[10,11],[1,3],[3,9],[9,10],[11,13],[3,6],[6,8],[8,9],[10,13],[0,6],[8,13]],[0,768,2048,2688,3456,5040,5376,6888,7168,9408,11088,12663,14588,16128]],[[[0,10],[0,6],[0,1],[1,6],[1,2],[2,6],[2,3],[3,6],[3,4],[3,7],[4,5],[4,7],[5,6],[5,9],[6,10],[6,8],[6,11],[7,9],[8,10],[8,12],[8,11],[9,11],[10,12],[11,12]],[0,630,1330,2130,3282,4818,6930,7890,8250,10450,11550,12210,13200]]],M=(1<<24)-1;
const vals=S.map(([E,x])=>E.map(([a,b])=>x[b]-x[a]));
function pop(x){let n=0;for(;x;x&=x-1)n++;return n;}
let raw=[[],[]];
for(let a=0;a<2;a++){const [G,C]=S[a];for(let s=1;s<1<<(C.length-2);s++){
 let z=s<<1,m=0,w=0;for(let i=0;i<24;i++){let [u,v]=G[i];if(((z>>u)^(z>>v))&1){w=Math.max(w,vals[1-a][i]);m|=1<<i;}}raw[a].push([m,w]);}}
if(raw.flat().some(([m])=>pop(m)<3))throw Error("small full cut");
function cuts(cap){let out=[];for(let x of [...new Set(raw.flat().filter(x=>x[1]<=cap).map(x=>x[0]))].sort((x,y)=>pop(x)-pop(y)))if(!out.some(v=>(v&x)===v))out.push(x);return out;}
function bases(D,r){const seen=new Set(),ans=new Set();function walk(s,d){if(seen.has(s))return;seen.add(s);let i=D.find(x=>!(x&s));if(i===undefined){ans.add(s);return;}if(!d)return;for(;i;i&=i-1)walk(s|(i&-i),d-1);}walk(0,r);return [...ans];}
const caps=[3465,3960,4200,4608,4620,4800,4950,5040,5280,5376,5600,5632,5760,5775],
 sizes=[1,2,2,2,3,4,5,6,7,7,8,8,9,9], results=[];
for(let i=0;i<caps.length;i++){
 const D=cuts(caps[i]),r=sizes[i],B=bases(D,r),mem=new Map();
 if(!B.length||bases(D,r-1).length)throw Error("clean budget");
 function go(s,f,k,L){
  if(!L.length)return false;if(k===0||pop(s)===r)return true;
  const key=s+f*2**24;if(mem.has(key))return mem.get(key);
  let a=0,b=M;for(let z of L){a|=z;b&=z;}
  if(b&~s){mem.set(key,false);return false;}
  for(let z=a&~(s|f);z;z&=z-1){
   const q=z&-z,yes=[],no=[];for(let b of L)(b&q?yes:no).push(b);
   if(go(s,f|q,k-1,no)&&go(s|q,f,k,yes)){mem.set(key,true);return true;}
  }
  mem.set(key,false);return false;
 }
 results.push(r+(go(0,0,2,B)?2:3));
}
if(results.join()!=="3,4,5,5,6,7,8,8,9,9,10,11,11,11")throw Error("spectrum");
~~~
