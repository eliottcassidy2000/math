# Erdős #151 for sparse six- and seven-color triangle quotients

Let G have n vertices. Let H(n) be the minimum independence number of a triangle-free n-vertex graph. A safe set is a vertex set containing no whole maximal clique of size at least two, so #151 asks for a safe set of size H(n). See the [formal problem](https://github.com/google-deepmind/formal-conjectures/blob/main/FormalConjectures/ErdosProblems/151.lean) and the [earlier marked-selector reduction](https://github.com/eliottcassidy2000/math/commit/7a819da79905fe9401fb4e3539d759ef2baf6789).

**Sufficient conditions.** Properly color only the edges that occur in triangles, not necessarily the other edges. Record every three-label type that is used by some triangle in G. Then #151 holds if any of the following are true:

1. There are at most five labels (no condition on the types).
2. There are six labels and at least two distinct triangle types are absent.
3. There are seven labels and at most seventeen triangle types occur.

This is about the exposed triangle skeleton: the omitted edges need not be properly vertex-colored, and the graph itself need not be K4-free. The six-color criterion is sharp for a universal pair-of-label palette: with just one absent type no such palette works. That does not make it sharp for the actual graph problem.

## From a palette to a safe set

Find a red/blue palette on the pairs of labels with no monochromatic triangle of any **occurring** type. Pull it back to the triangle edges of G, then color every edge in no triangle red. The red graph is triangle-free, because any red triangle in G could not contain an edge in no triangle and would have to be an occurring monochromatic type. It meets each maximal edge (a maximal two-clique is necessarily an edge in no triangle). It also meets every maximal clique of size at least three because each triangle in that clique contains a red edge. Hence any independent set of the red graph is safe; some have size at least H(n).

For five labels use C5 and its complement. For six, the orbit of two distinct triples is determined by intersection size 0,1,2. The following explicit red-edge lists on labels 0 to 5 each have exactly the indicated two monochromatic types; all unlisted edges are blue:
```
intersection 0: 04 05 13 15 23 24                 -> 012,345
intersection 1: 01 04 05 13 15 23 24              -> 015,345
intersection 2: 03 04 05 12 14 15 23              -> 245,345
```
Relabel a list to the two absent types. To see why at least two are needed for a universal-six-label result, each vertex contributes d(5-d)<=6 to the twice-count of nonmonochromatic triangles, where d is its red degree. Thus at most 18 of the 20 triples can be nonmonochromatic.

## Exact seven-label test

There are 35 types. To handle at least 18 absent types, it suffices to check exactly 18 of them. First compute every four-type monochromatic support in a coloring of K7; there are 2,520 distinct such supports. Most 18-sets already contain one of them. Exactly 1,435 candidate absence ledgers avoid every such support. Each of these admits a palette with a larger monochromatic support contained in that ledger, verified by the second test below. Reuse of a palette across all larger absence ledgers is by containment, so no monotonicity in an underlying graph is being assumed.

```js
const E=[],T=[],D=Array(7).fill(0);
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)E.push([i,j]);
E.forEach(([i,j],k)=>{D[i]|=1<<k;D[j]|=1<<k;});
const id=(i,j)=>E.findIndex(([a,b])=>i===a&&j===b);
for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)
  T.push((1<<id(i,j))|(1<<id(i,k))|(1<<id(j,k)));
const pop=x=>{x-=((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const key=(a,b,c,d)=>((a*35+b)*35+c)*35+d;
const support=new Uint8Array(35**4);
for(let s=0;s<1<<20;s++){ // complement symmetry fixes last pair to blue
  let v=70;
  for(const mask of D){const d=pop(s&mask);v-=d*(6-d);}
  if(v!==8)continue;
  const m=[];T.forEach((a,i)=>{if(!(s&a)||(s&a)===a)m.push(i);});
  if(m.length!==4)throw Error("mixed-triangle count");
  support[key(...m)]=1;
}
if(support.reduce((a,b)=>a+b,0)!==2520)throw Error("wrong support count");
const A=[];let residual=0;
function search(i,d){
  if(d===18){
    residual++;
    const absent=new Uint8Array(35);
    for(const j of A)absent[j]=1;
    const required=T.filter((_,i)=>!absent[i]);
    for(let s=0;s<1<<20;s++)
      if(required.every(m=>(s&m)!==0&&(s&m)!==m))return;
    throw Error("uncolored ledger");
  }
  for(;i<=35-18+d;i++){
    let found=false;
    for(let a=0;a<d&&!found;a++)for(let b=a+1;b<d&&!found;b++)
      for(let c=b+1;c<d&&!found;c++)if(support[key(A[a],A[b],A[c],i)])found=true;
    if(!found){A.push(i);search(i+1,d+1);A.pop();}
  }
}
search(0,0);
if(residual!==1435)throw Error("residual count");
```

Comparison with the [Ramsey-circuit sunflower repair](https://github.com/eliottcassidy2000/math/blob/329b6545706c8bea17d29597b39b4428caf36b35/research/ramsey-mission-sunflower-repair-and-monotone-half-clique.md): a C5 simultaneously supplies the five-color palette and the smallest counterexample to the naive three-sunflower threshold. Comparison with [the punctured-bank theorem](https://github.com/eliottcassidy2000/math/blob/551e4b1874bbe5ab6c4bd5c22c49f06cd472cacb/research/half-clique-punctured-multipartite-bank-permutation-repair.md): missing type locations matter; a ledger of labeled omissions, not just classical Ramsey number growth, is the transportable object. The general #151 claim remains open.
