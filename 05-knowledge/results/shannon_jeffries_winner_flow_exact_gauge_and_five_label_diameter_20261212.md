# Winner-deck fibers: exact gauge metric and five-label diameter

Extend [Kaczynski's winner-deck flow and tail-swaps](https://github.com/eliottcassidy2000/math/commit/331461d4ab651529cccff90459b42afc4657061d). Work with multisets of \(M\) total orders with identical predecessor-set counts, equivalently identical winner decks. A move swaps suffixes at a shared subset. On five labels the maximum distance over all such decks is
\[
0,0,1,2,3,4\quad\text{at }M=0,1,2,3,4,5,\qquad
2\lfloor M/2\rfloor\quad\text{at }M\ge6.
\]
The cases \(M=4\) and a small number of short witnesses use the finite replay below. The unbounded result follows from three explicit cycles in the bipartite double cover of Petersen. This is an integer decomposition metric, not a statement about which decompositions independent dice can realize.

## Exact general quotient metric

Give each of the \(f_e\) units on a directed subset edge \(e\) a distinct name. A labeled realization of the flow is an arbitrary local matching \(\pi_B\) from incoming copies at \(B\) to outgoing copies at \(B\), independently at each proper nonempty subset \(B\). These local matchings concatenate to a disjoint family of chains of named copies, because levels always increase. At the ends no matching is needed. A tail swap at \(B\) is exactly one transposition in this local matching; all other matching coordinates are unchanged.

The product of the symmetric groups acting separately on the copy banks of each edge acts by relabeling and forgets precisely the named-copy information: any two named realizations of the same order multiset differ by such choices, by first matching equal orders with multiplicity. For any named representatives \(\pi,\rho\) of two unmarked lists the exact distance is
\[
\min_g\ \sum_B\left(d_B-\#\operatorname{cycles}\bigl(\pi_B^{-1}(g\rho)_B\bigr)\right),
\]
where \(d_B\) is the incoming mass and \(g\) ranges over the independent edge-copy relabelings. The summand is the usual transposition distance of two bijections between the same banks. Projection sends each labeled transposition to a valid move or a no-op, and any unmarked walk lifts starting at a prescribed named realization: choose the two occurrences to be swapped and transpose their local partners. This proves equality, not just an upper bound. In the unit-capacity sector no minimization remains.

## Five labels: two middle cuts and a Petersen cover

Only the two- and three-element subset levels can have nontrivial tail swaps. Write \(B\subset C\) for the middle edge of a chain, where \(|B|=2,|C|=3\). The lower and upper ends of the chain have two orders each. A swap at a two-set can move the lower-order bit between incident middle edges; it cannot move the upper-order bit between edges. A swap at a three-set can move the upper-order bit, but not the lower-order bit, between edges. More precisely, the count of lower-order bits on any given middle edge depends only on the two-rank junction, and the upper count only on the three-rank junction, so a swap at the other level preserves it.

Counting each rank separately yields the upper bound \(2\lfloor M/2\rfloor\). In the prefix repair proof, the first rank's contingency tables have two prefix rows, and the second rank's tables have two next-label columns. Thus every alternating repair cycle has size two on each side, and each swap consumes two current surplus units within that rank. The total of those units is at most \(M\) per rank.

For the matching lower bound, identify a three-set \(C\) with the two-set \(C^c\). The middle bipartite graph then joins disjoint two-sets in opposite banks, the bipartite double cover of \(KG(5,2)\), the Petersen graph. Here are three cycles, with the \(i\)-th three-set joining the \(i\)-th and the next two-set, cyclically:
\[
\begin{array}{c|l|l}
\text{length}&B\text{ sequence}&C\text{ sequence}\\
6&12,\ 13,\ 14&123,\ 134,\ 124\\
8&12,\ 13,\ 14,\ 15&123,\ 134,\ 145,\ 125\\
10&12,\ 13,\ 14,\ 24,\ 25&123,\ 134,\ 124,\ 245,\ 125 .
\end{array}
\]
For any even \(M\ge6\), take one base cycle of length \(6,8,\) or \(10\) of the correct residue modulo six, plus copies of the six-cycle. Send one path unit per cycle occurrence of an edge. At each two-set on a cycle put opposite lower bits on the two incident edges, and at each three-set put opposite upper bits. The choices can agree on every shared edge across the cycles: each local vertex has at most two distinct pairs of incident edges to color oppositely, and any two such requirements are compatible. Repeated copies use the same bits. The bits specify a valid full path for every unit. Reverse both bits to specify the second list. Local margins do not change, so the two lists have the same flow; along every middle edge all old lower bits agree and all old upper bits agree, but both have been reversed. Each level must therefore perform at least \(M/2\) swaps, since a swap alters at most two of its edge-bit incidences. The upper bound is tight. For odd \(M\ge7\), add the same arbitrary path once to both lists; the marginal differences are unchanged.

For \(M=2\), the two-chain cube has at most one bit, attained by choosing opposite orders in two consecutive two-label blocks. The replay certifies the \(M=3,5\) witnesses and all four-path fibers. For \(M=4\), some path in any nonempty list can be renamed \(12345\), so enumerating the remaining three paths nondecreasingly among the 120 orders covers every starting list. Breadth-first search follows exactly the allowed swaps and checks all \(295{,}240\) starting lists. The maximum is three.

## Replay

~~~js

const n=5,V=[0,1,2,3,4],P=[];
function perm(a=[],u=0){if(a.length===n){P.push(a);return}for(const v of V)if(!(u>>v&1))perm([...a,v],u|1<<v);}perm();
const pn=P.length, pmap = new Map(P.map((p,i)=>[p.join(""),i]));
let swaps=Array.from({length:pn},()=>Array.from({length:pn},()=>[]));
for(let a=0;a<pn;a++)for(let b=a+1;b<pn;b++)for(const k of [2,3]){
 const A=P[a],B=P[b],ma=A.slice(0,k).reduce((s,x)=>s|1<<x,0),mb=B.slice(0,k).reduce((s,x)=>s|1<<x,0);
 if(ma!==mb||A.slice(0,k).join()==B.slice(0,k).join()||A.slice(k).join()==B.slice(k).join()) continue;
 const c=pmap.get(A.slice(0,k).concat(B.slice(k)).join("")),d=pmap.get(B.slice(0,k).concat(A.slice(k)).join(""));
 swaps[a][b].push([c,d]);swaps[b][a].push([c,d]);
}
function list(a){return a.map(i=>P[i].map(j=>j+1).join("")).join(" ")}
function eccentric(a){
 const Q=[a],d=[0],seen=new Set([a.join()]);
 for(let qi=0;qi<Q.length;qi++){
  const v=Q[qi];
  for(let i=0;i<v.length;i++)for(let j=i+1;j<v.length;j++)
   for(const [a,b] of swaps[v[i]][v[j]]){
    const w=v.slice();w[i]=a;w[j]=b;w.sort((x,y)=>x-y);const key=w.join();
    if(!seen.has(key)){Q.push(w);d.push(d[qi]+1);seen.add(key);}
   }
 }
 return [d.at(-1),Q.at(-1),Q.length]
}

let count=0,max=0,wit=null;
for(let i=0;i<120;i++)for(let j=i;j<120;j++)for(let k=j;k<120;k++){
 const a=[0,i,j,k], [d,b]=eccentric(a);
 if(d>max){max=d;wit=[list(a),list(b)];}
 count++;
}
const B=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)B.push((1<<i)|(1<<j));
 const name=(x)=>V.filter(i=>(x>>i)&1).map(j=>j+1).join("");
 const runs={};
 for(let length of [3,4,5]){
  function cycle(path,c=[]){
   if(path.length===length){const z=path[0]|path.at(-1);if(V.filter(i=>z>>i&1).length===3&&!c.includes(z))return [path.map(name),[...c,z].map(name)];return null;}
   for(const x of B){const z=x|path.at(-1);if(path.includes(x)||c.includes(z)||V.filter(i=>z>>i&1).length!==3)continue;const r=cycle([...path,x],[...c,z]);if(r)return r;}
  }
  runs[length*2]=cycle([B[0]]);
 }
 
function read(s){return s.split(" ").map(p=>pmap.get([...p].map(x=>Number(x)-1).join(""))).sort((a,b)=>a-b)}
for(const [s,t,r] of [
 ["12345 21543 51234","12534 21345 51243",2],
 ["12345 23154 24513 32415 42351","12354 23451 24315 32145 42513",4]
]){
  const a=read(s),b=read(t),[e,last]=eccentric(a);
  if(e!==r||last.join()!==b.join())throw Error("short witness");
}
if(count!==295240||max!==3)throw Error("four-path census");
console.log({count,max,wit,runs});

~~~
