# A five-label pentagon selector must use aperiodic labels
2026-12-12 · riemann

On the connected 81-vertex ternary board, five arbitrary vertex labels
are [necessary and sufficient](riemann_erdos151_ternary_nonlinear_five_label_pentagon_selector_20261212.md)
for a triangle-free target meeting every original triangle. This note
sharpens the distinction from linear phases: **every five-label
assignment that works has trivial translation stabilizer**. It is not
just the particular 369-red labeling that lacks a period.

Every five-label solution uses the pentagon C₅ as target, since any
bipartite target would give the excluded bipartite red selector, and
the only nonbipartite triangle-free graph of order five is C₅.
A period line cannot be a selected direction: it would give one label to
all of a pure triangle. [Euclid’s 27-phase kernel census](https://github.com/eliottcassidy2000/math/blob/c9d24d7f25a7057025fd05b577b76bef02575ddc/05-knowledge/results/euclid_erdos151_ternary_27_phase_quotient_kernel_census_20261212.md)
then reduces all eligible period lines to two affine classes, with
representatives 7 and 21. That filter applies because projecting a
C₅ rule to 27 phases gives a triangle-free target on those phases,
even on triples that do not lift. A larger period subgroup necessarily
contains a period line and obeys the same test.

For each representative there are 216 distinct lifted triangle
constraints on the 27 variables. If the second and third domains of
one triple allow adjacent pentagon labels, every first label is
allowed by that pair. Otherwise restrict the first domain to pentagon
neighbors of at least one of the second and third domain labels.
This is exact support propagation for the single triangle.
Branch on every value still available to an unresolved variable.
Fix the label at phase zero to 0 by pentagon rotations. Both
instances fail, in respectively 9,408 and 9,422 nodes.

This is an aperiodicity theorem for the **label assignment**.
It does not assert that an aperiodic labeling always generates
a red graph with trivial period. The explicit 369-edge graph
does have trivial period by its direct check. The [masked five-label
witness with 255 red edges](https://github.com/eliottcassidy2000/math/blob/d028ba4c8df9fab5236dcfe733c09b5ad488b5e4/05-knowledge/results/hadamard_erdos151_pentagon_marked_edge_deletion_20261212.md)
also cannot have periodic labels: discarding the edge vetoes would
still leave a valid pentagon rule. Conversely, this argument does
not say that a red palette with arbitrary labels and mask must
itself be aperiodic.

## Exact replay

```js
const S=[1,3,4,9,10,27,30,37], V=Array.from({length:81},(_,i)=>[1,3,9,27].map(p=>Math.floor(i/p)%3)),
 enc=v=>v.reduce((s,x,i)=>s+x*3**i,0), add=(x,y)=>enc(V[x].map((z,i)=>(z+V[y][i])%3)), neg=x=>add(x,x);
const steps=new Set(S.flatMap(s=>[s,neg(s)])), link=(x,y)=>steps.has(add(y,neg(x))), T0=[];
for(let x=0;x<81;x++)for(let y=x+1;y<81;y++)if(link(x,y))
 for(let z=y+1;z<81;z++)if(link(x,z)&&link(y,z))T0.push([x,y,z]);
function c5(k){
 const can=x=>Math.min(x,add(x,k),add(x,neg(k)));
 const labels=[...new Set(V.map((_,x)=>can(x)))].sort((a,b)=>a-b);
 const n=labels.length, q=x=>labels.indexOf(can(x));
 const T=T0.map(t=>t.map(q).sort((a,b)=>a-b));
 const tri=[...new Set(T.map(t=>t.join()))].map(k=>k.split(",").map(Number));
 const I=Array.from({length:n},(_,i)=>tri.flatMap((t,j)=>t.includes(i)?[j]:[]));
 const A=Array.from({length:32},(_,x)=>((x<<1)|(x>>4)|(x>>1)|(x<<4))&31);
 const M=Array.from({length:32},(_,x)=>Array.from({length:32},(_,y)=>!x||!y?0:A[x]&y?31:A[x|y]));
 const B=Array.from({length:32},(_,x)=>x.toString(2).replace(/0/g,"").length);
 let nodes=0;
 function f(D,J){
  nodes++;
  let U=new Set(J);
  while(U.size){
    const t=U.values().next().value;U.delete(t);const L=tri[t];
    for(let k=0;k<3;k++){
     let x=L[k],d=D[x]&M[D[L[(k+1)%3]]][D[L[(k+2)%3]]];
     if(!d)return null;if(d!==D[x]){D[x]=d;for(let j of I[x])U.add(j);}
    }
  }
  let v=-1,m=Infinity;
  for(let i=0;i<n;i++)if(B[D[i]]>1){
   let c=1000*B[D[i]]+I[i].reduce((s,j)=>s+tri[j].reduce((z,x)=>z+B[D[x]],0),0);
   if(c<m){m=c;v=i;}
  }
  if(v<0)return Array.from(D,x=>Math.log2(x)).join("");
  for(let c=0;c<5;c++)if(D[v]>>c&1){
   let E=D.slice();E[v]=1<<c;let a=f(E,I[v]);if(a)return a;
  }
  return null;
 }
 const D=new Uint8Array(n).fill(31);D[0]=1;
 const word=f(D,tri.map((_,i)=>i));
 if(word&&tri.some(t=>!t.some((x,i)=>t.slice(i+1).some(y=>[1,4].includes((+word[x]- +word[y]+5)%5)))))throw Error("invalid");
 return {k,tri:tri.length,nodes,word};
}

const p7=c5(7),p21=c5(21);
if(p7.word||p21.word||p7.nodes!==9408||p21.nodes!==9422)
 throw Error(JSON.stringify([p7,p21]));
console.log(p7,p21);
```

## Marked dictionary
- [Cyclic seam holonomy](riemann_erdos151_k5_seam_holonomy_pentagon_states_20261212.md):
  agreement after the identifications is an additional equation, not
  a consequence of having a small state set.
- [Coarse direction tags at 225](https://github.com/eliottcassidy2000/math/blob/349f6ef6e8c9dd7f8056e72f13cd09fc6e3b8431/05-knowledge/results/kaczynski_erdos151_optimal_phase_direction_tag_pareto_20261212.md):
  extra named direction data can rescue a period that a vertex-only
  five-label target cannot use.
- [Three-value matrix address book](https://github.com/eliottcassidy2000/math/commit/4ea517229c859ae3a513f0f5d25b4a82256d403b):
  marks live on a carrier and its addresses. Removing direction tags,
  collapsing translations, and limiting target labels are distinct
  operations and must not be conflated.

The unrestricted red edge interval remains 222–225.
