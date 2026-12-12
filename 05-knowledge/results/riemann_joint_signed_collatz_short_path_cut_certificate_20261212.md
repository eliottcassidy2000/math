# Joint signed Collatz charts: short colored paths force more edits

At 27 sites compare the integer clocks U±(x)=4x±1 modulo 27 with the digit clocks V±=(I+N)x±e₀ over F₃³, encoding the three coordinates as balanced ternary digits as in [Euler's joint signed obstruction](./euler_joint_signed_collatz_frobenius_repair_obstruction_20261212.md). There is one free bijection of the sites, shared by both signs. Score a mismatch for each pair (source,sign) whose successor is wrong. The sign-isolated optimum is three each; Euler's compound-cycle argument bounds the joint optimum between 10 and 19. The added certificate below bounds it between **14 and 19**. This is not yet an exact joint optimum.

## Local constraints on which arcs can be wrong

View each clock pair as a graph with two directed colors, and also allow traversing each arc backwards. In the target graph take a simple colored cycle or simple colored open path. If no starting point in the source realizes its word with the right closure and without premature vertex repetition, the target path or cycle must contain a mismatched arc. For a simple *closed* motif with a valid lift, only the last vertex may repeat the first. The criterion uses injectivity, not merely the number of fixed points of a word. It is valid after arbitrary relabeling because the inverse of a proposed relabeling must preserve all correct target arcs and their inverse traversals.

For example, the target open path (0,26,25,18,11,3,5,4,6) uses word (0,0,0,3,2,3,3,0), where 0,1 mean forward −,+ and 2,3 mean their inverses. All 27 integer lift attempts repeat by step 8: the first repeat indices depend only on the seed modulo 9 and are (8,6,8,8,8,5,4,8,8). Thus this obstruction would not be found by selecting a short target cycle. It is a forced cut in a path with nine distinct target vertices, not a universal length-eight relation in the source.

Also include the nine edge-disjoint clauses given by lifting each 3-cycle of V+ V−⁻¹ to an alternating closed walk. They cover 54 distinct directed color arcs and each requires a cut, since U+ U−⁻¹ has no 3-cycle. The clauses together exploit the same-transporter requirement: incompatible walks do not argue about two separately chosen labelings.

## Exact finite cut certificate

The replay enumerates forbidden simple paths and cycles up to length nine, removes supersets, and uses only the clauses of length up to eight. These 612 clauses have sizes 6,7,8 with counts 9,30,573. For a budget k, branch on the first selected available arc of an uncovered clause; in each branch exclude the earlier choices in that clause. Correctness also permits pruning a node when a greedy packing of pairwise disjoint available-arc sets exceeds the budget. This is exact for the cut constraints; those constraints are only necessary for a global bijection. Budgets 9,10,11,12,13 are excluded, with 1,399; 14,858; 93,188; 493,854; and 2,453,723 search nodes respectively (ordering in the replay below). The 612-clause relaxation has optimum exactly 14: one hitting set, with arc index 27·sign+tail and sign order minus, plus, is (32,41,35,22,46,44,27,13,29,52,26,47,39,21). Its surviving graph is connected; trying each of the 27 source images of its vertex zero and propagating along the colored arcs yields no injective realization. Thus the local cut relaxation can stop before giving a genuine bijection.

The next exact step is to require a compatible placement of every connected piece of the surviving colored graph, rather than merely forbidding short locally unrealizable motifs. No equivalence is claimed with tournament arc-edit distance or with the Pell count under fixed digit labels.

Three structural draws: the C₂₇ carousel (recover a cycle by examining pairs rather than treating every equal cardinality as equivalent), Rule30 forbidden return words (a repeated state along one word can obstruct a proposed orbit embedding), and #151 frozen repairs (packing disjoint forced obstructions as an edit lower bound).

## Replay (JavaScript)

```
const mod=(a,m)=>((a%m)+m)%m,bal=x=>mod(x+1,3)-1,H=[-1,1],N=27,R=Array.from({length:N},(_,i)=>i);
function V(x,e){let a=bal(x),b=bal((x-a)/3),c=bal((x-a-3*b)/9);return mod(bal(a+e)+3*bal(a+b)+9*bal(b+c),27);}
const U=H.map(e=>R.map(x=>mod(4*x+e,27))),T=H.map(e=>R.map(x=>V(x,e)));
const inv=f=>R.map(x=>f.indexOf(x)),Ut=U.map(inv),Tt=T.map(inv);// 0,1 are forward minus/plus; 2,3 are their inverses.
const B=Array.from({length:54},(_,i)=>1n<<BigInt(i));
function constraints(L,from,to){
 let D=from.concat(from.map(inv)), E=to.concat(to.map(inv)), all=new Set();
 function go(start,x,w,seen,mask,dep){
  if(dep===L)return;
  for(let j=0;j<4;j++){
   let y=D[j][x], edge=B[(j%2)*27+(j<2?x:y)];
   if(y===start&&dep>0&&!(mask&edge)){
    if(w.every(([z,k])=>E[j][z]!==k))all.add(mask|edge);
   }else if(!(seen>>y&1)){
    let v=[];
    for(let [z,k,q] of w){
     let nx=E[j][z];
     if(!(q>>nx&1))v.push([nx,k,q|(1<<nx)]);
    }
    if(!v.length)all.add(mask|edge);
    else go(start,y,v,seen|(1<<y),mask|edge,dep+1);
   }
  }
 }
 for(let s of R)go(s,s,R.map(x=>[x,x,1<<x]),1<<s,0n,0);
 return all;
}
let cuts=constraints(9,T,U), vis=new Set();
for(let x of R){
 if(vis.has(x))continue;
 let m=0n;
 for(let y=x;!vis.has(y);){
  vis.add(y);let tail=Tt[0][y];m|=B[tail]|B[tail+27];y=T[1][tail];
 }
 cuts.add(m);
}
let raw=[...cuts].map(m=>[m,B.flatMap((b,i)=>b&m?[i]:[])]).sort((a,b)=>a[1].length-b[1].length);
let es=[];
for(const [m,e] of raw)if(!es.some(c=>(m&c.m)===c.m))es.push({m,e});
function solve(k,cap=8){
 let visits=0,sol=null;
 function go(cs,avail,budget,picked){
  visits++;
  if(!cs.length){sol=picked;return true;}
  if(!budget)return false;
  let pack=0n,np=0,bb=null,min=55;
  for(let c of cs){
   let rem=c.m&avail;if(!rem)return false;
   if(!(pack&rem)){pack|=rem;if(++np>budget)return false;}
   let opts=c.e.filter(i=>rem&B[i]);
   if(opts.length<min){min=opts.length;bb=opts;}
  }
  const score=Array(54).fill(0);
  for(let c of cs)for(let i of c.e)score[i]++;
  bb.sort((a,b)=>score[b]-score[a]);
  for(let i of bb){
   let b=B[i],rest=cs.filter(x=>!(x.m&b));
   avail^=b;
   if(go(rest,avail,budget-1,picked.concat(i)))return true;
  }
  return false;
 }
 let sub=es.filter(c=>c.e.length<=cap);
 let ok=go(sub,(1n<<54n)-1n,k,[]);
 return {k,ok,visits,clauses:sub.length,sol};
}
for(let k=9;k<=13;k++){
 const z=solve(k);
 if(z.ok||z.clauses!==612)throw Error(JSON.stringify(z));
 console.log(z);
}
const cut=new Set([32,41,35,22,46,44,27,13,29,52,26,47,39,21]);
if(es.filter(c=>c.e.length<=8).some(c=>c.e.every(i=>!cut.has(i))))throw Error("not a hitting set");
const D=T.concat(Tt), E=U.concat(Ut), V=[0], seen=new Set(V), edges=[];
for(let x of V)for(let j=0;j<4;j++){
 let y=D[j][x],i=27*(j%2)+(j<2?x:y);
 if(cut.has(i))continue;
 edges.push([x,y,j]);if(!seen.has(y)){seen.add(y);V.push(y);}
}
if(V.length!==27)throw Error("not connected");
for(let k of R){
 let f=Array(27).fill(-1);f[0]=k;let ok=true;
 for(let [x,y,j] of edges){
  let z=E[j][f[x]];
  if(f[y]!==-1&&f[y]!==z){ok=false;break;}
  f[y]=z;
 }
 if(ok&&new Set(f).size===27)throw Error("global realization found");
}
```
