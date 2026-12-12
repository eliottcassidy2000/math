# Cyclic targets cannot retain the optimal periodic red graphs

For the two-tag and three-tag periodic 225-red orbits, getting a homomorphism to any triangle-free **cactus** target requires deleting respectively at least **9** and **14** red edges. Getting a homomorphism to any single cycle or path requires at least **9** and **12** respectively. These are not claims that the deletion bounds are attained. This addresses the red graph of a fixed selector, not how to choose another selector.

## The signed pentagon obstruction

In a triangle-free loopless target the image of a 5-cycle under a graph homomorphism is a simple 5-cycle: a repeated vertex would give an odd closed subwalk of length at most three. Suppose the target admits an edge orientation in which every 5-cycle is directed. Its orientation would pull back to one with every 5-cycle of the source directed. This property holds for C5 by circulation and for every triangle-free cactus because its distinct cycles are edge-disjoint; it also holds vacuously for any triangle-free target lacking pentagons.

Give each named source pentagon a reference traversal. To direct it one chooses a sign. Each common edge between two pentagons forces equality or opposition of their signs according to its reference directions. Thus a triangle in the signed pentagon overlap graph with negative sign product is an obstruction. Two such pentagons cannot disagree on the required relative sign on different edges in any triangle-free graph: adjacent common edges propagate their signs, and for disjoint common edges, reversing only one would require one of the forbidden chords of the first 5-cycle (only one vertex remains available to avoid the two chords). So three is the least number possible in a signed intersection cycle, and both representatives contain such triples.

For each representative take the witness packets below and all nine translations in its phase kernel. Each packet must lose an edge before a pentagon-orientable target can accept the surviving graph. With the shown weights each physical edge lies in packets of total weight at most one. The weights are 1 for the single two-tag base packet and 1/2 for each of the three three-tag base packets. Thus respectively at least 9 and ceil(27/2)=14 physical edges must be deleted. The code checks the signed products and edge loads exactly in half-units.

## Odd cycles at other lengths

For a homomorphism into an odd cycle C_l, its l alternating cuts each omit a different target edge and retain the other l−1. Averaging their pulls back shows that if d source edges are deleted then (l−1)(225−d)/l is at most the original maximum cut. By [Hadamard's exact max-cut results](https://github.com/eliottcassidy2000/math/blob/150be53a3686245761038c1a13031adc98f3708e/05-knowledge/results/hadamard_erdos151_225_orbit_maxcut_odd_cycle_packing_20261212.md), these cuts are at most 186 and 183. For l≥9 the resulting bounds on d are 16 and 20 or stronger. For l=7 the direct bounds are 8 and 12. Equality d=8 for the two-tag orbit would make all seven pulled-back cuts maximal. Consecutive alternating cuts can be chosen to differ at exactly one target vertex. The corresponding pulled-back sets differ by that entire color class. But any side of a maximal cut of this orbit has size 39, 40, 41 or 42, so each class would have size at most three. Seven such classes cannot cover 81 vertices. This improves d=8 to d≥9. Even cycles and paths are bipartite and use the stronger original 39/42 bounds.

```js
const info=[{"phase":1,"red":39,"R":["000001011","010001001","101100000","000100011","110000100","110001001","000110100","001010001"]},{"phase":2,"red":42,"R":["101000001","100001001","000110100","110000001","100010110","100000011","010110000","011001000"]}];
const packs=[[{"C":[[0,10,11,65,74],[11,17,24,18,65],[18,48,75,74,65]],"w":2}],[{"C":[[0,1,28,65,74],[0,1,19,29,8],[1,19,49,45,28]],"w":1},{"C":[[0,3,23,14,10],[3,12,63,67,23],[10,14,23,67,40]],"w":1},{"C":[[0,1,11,65,74],[0,1,61,56,9],[0,9,11,65,74]],"w":1}]];
function targetData(p){
const {phase,R}=p,n=81,S=[1,3,4,9,10,27,30,37],D=[1,3,9,27],A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>D.reduce((s,k)=>s+k*((Math.floor(i/k)+Math.floor(j/k))%3),0)));
const coord=i=>{const[x,y,z,t]=D.map(k=>Math.floor(i/k)%3);return [(x+y)%3,(phase*(x+z)+t)%3];};
const E=[],N=A.map(()=>[]);
for(let i=0;i<n;i++){const [a,b]=coord(i);for(let j=0;j<8;j++)if(R[j][a+3*b]==="1"){const u=A[i][S[j]];E.push([i,u]);N[i].push(u);N[u].push(i);}}
const C=[];function dfs(P){const j=P.at(-1);if(P.length===5){if(P[1]<P[4]&&N[j].includes(P[0]))C.push(P);return;}
for(const k of N[j])if(k>P[0]&&!P.includes(k))dfs([...P,k]);}
for(let x=0;x<n;x++)dfs([x]);return {E,N,C};
}
function check(I,W){
 const {E,C}=targetData(I),key=(a,b)=>Math.min(a,b)*81+Math.max(a,b), allow=new Set(E.map(([a,b])=>key(a,b)));
 const V=Array.from({length:81},(_,i)=>[1,3,9,27].map(p=>Math.floor(i/p)%3));
 const add=(a,b)=>V[a].reduce((s,x,j)=>s+(x+V[b][j])%3*3**j,0);
 const G=V.flatMap(([x,y,z,t],i)=>(x+y)%3===0&&(I.phase*(x+z)+t)%3===0?[i]:[]);
 const domain=X=>new Map(X.map((a,i)=>{const b=X[(i+1)%5];return [key(a,b),a<b?1:-1];}));
 const loads=new Map();let total=0;
 for(const {C:P,w} of W){
  const Z=P.map(domain);
  for(let j=0;j<3;j++)if(new Set(P[j]).size!==5||[...Z[j].keys()].some(e=>!allow.has(e)))throw Error("not pentagon");
  let sign=1;
  for(let j=0;j<3;j++){const A=Z[j],B=Z[(j+1)%3],h=[...A.keys()].find(e=>B.has(e));if(h==null)throw Error("no overlap");sign*=A.get(h)*B.get(h);}
  if(sign!==-1)throw Error("positive packet");
  for(const g of G){const E=new Set();for(const P0 of P)P0.forEach((x,j)=>E.add(key(add(x,g),add(P0[(j+1)%5],g))));
   for(const x of E){if(!allow.has(x))throw Error("not a translation");loads.set(x,(loads.get(x)??0)+w);}
   total+=w;
  }
 }
 if(G.length!==9||Math.max(...loads.values())>2)throw Error("packing");
 return Math.ceil(total/2);
}
if(info.map((d,i)=>check(d,packs[i])).join()!=="9,14")throw Error("wrong certificate");
```
