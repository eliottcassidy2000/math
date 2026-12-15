# Partial branch erasure gives five distinct apparent holonomy groups

The [full context-loss calculation](https://github.com/eliottcassidy2000/abstract-structures/blob/ab156ece12f21fc83e7675fab026e11ed111ba77/abstract-concepts/hoffman-singleton-six-label-context-loss-group.md) compares exact branch names (trivial physical holonomy) with total erasure (A6). Intermediate reports can be classified completely. In particular, **two retained colors are not enough to specify the apparent group**: a 4+1 report gives A5, while a 3+2 report already gives A6.

## Definition and exact gluing

In a fixed named chart, let F_i be the five matching involutions, and let a physical step i→j act by F_j F_i. A coarse observer keeps only a partition of the five branch names. Two successive physical moves can be stitched if the destination name of the first and source name of the second lie in the same coarse block. Their actual names need not be equal. Anchor the exact start and finish at a branch b, so that the reported loop has a well-defined reference.

Expanding the product for any such loop gives F_b on both ends and a product of factors F_i F_j in which i and j belong to one block, one factor per mismatched seam. Conversely each such factor is realized, after conjugating by F_b, by a two-step loop b→j, then i→b with one coarse seam. Concatenation at the exact base introduces no further mismatches. Hence the group is, up to conjugacy, generated precisely by all within-block relative maps. Moreover shortest word length in these generators is the exact smallest number of mismatched seams, not necessarily the number of transitions. Exact endpoint names are essential to this comparison.

## Exact classification over all 52 partitions

| Block sizes | Number of partitions | Group | Maximum minimum seam cost |
| --- | ---: | --- | ---: |
| 1+1+1+1+1 | 1 | trivial | 0 |
| 2+1+1+1 | 10 | C3 | 1 |
| 3+1+1 | 10 | A4 | 2 |
| 2+2+1 | 15 | A5 | 6 |
| 4+1 | 5 | A5 | 3 |
| 3+2 | 10 | A6 | 6 |
| 5 | 1 | A6 | 3 |

The round-robin construction on F5 union infinity represents any one-factorization of K6 up to relabeling, as in the full-erasure note. The replay uses that one chart but all 52 partitions, not just one representative per size. Order-12 cases have precisely three involutions which form the normal Klein subgroup, and eight elements of order three, giving A4. For the order-60 cases one can identify the group without guessing from the order distribution: it is an index-six subgroup of A6. The action on the six cosets is faithful by simplicity of A6, and its image is the index-two alternating subgroup of S6. The original subgroup is therefore isomorphic to a point stabilizer, A5. The order-360 cases contain only even permutations and hence coincide with A6.

Thus gluing cost separates partial charts even when group size does not: the two A5 reports need up to six versus three mismatches, and the two A6 reports likewise. This sharpens the warning for a comparison chart: knowing how many labels survived does not recover which products are genuine.

```js
const id=[0,1,2,3,4,5],F=Array.from({length:5},(_,i)=>id.map(j=>j===5?i:j===i?5:(2*i-j+10)%5));
const mul=(a,b)=>b.map(x=>a[x]), key=a=>a.join("");
function group(G){const seen=new Map([[key(id),0]]), items=[id],hist=[1];for(let i=0;i<items.length;i++)for(const g of G){let x=mul(g,items[i]),k=key(x);if(!seen.has(k)){let d=seen.get(key(items[i]))+1;seen.set(k,d);hist[d]=(hist[d]??0)+1;items.push(x);}}return [hist,items];}
function order(g){let p=id,k=0;do{p=mul(p,g);k++;}while(key(p)!==key(id));return k;}
const parts=[];function walk(i,P){if(i===5){parts.push(P);return;}walk(i+1,[...P,[i]]);for(let j=0;j<P.length;j++)walk(i+1,P.map((v,k)=>k===j?[...v,i]:v));}walk(0,[]);
const out={};for(const P of parts){const gens=P.flatMap(B=>B.flatMap(i=>B.filter(j=>j!==i).map(j=>mul(F[j],F[i]))));const [hist,elts]=group(gens),oh={};for(const g of elts){let o=order(g);oh[o]=(oh[o]??0)+1;}const shape=P.map(B=>B.length).sort((a,b)=>b-a).join("+"),signature=JSON.stringify([hist,oh]);const z=out[shape]??(out[shape]={});z[signature]=(z[signature]??0)+1;}
console.log(out);
```
