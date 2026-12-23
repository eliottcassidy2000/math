# Ternary Pollock: one cubic root count resolves the entire Frobenius clock

Standalone pure mathematics pass 000058; manifest only (minrank to LPN), source methods excluded. Builds on the 27-line cubic-surface result, not the source's security topic.

For p≥5, F(x)=x³+ax, a nonzero, and smooth target t as in the preceding theorem, set r=#roots of F(x)=t in F_p and M=Tr(Frob|Pic S_t). The preceding formula recovers M from N_3(t) and the fixed infinity elliptic curve. Then (r,M) determines the minimal extension making all 27 lines rational AND the complete Picard sequence M_e=Tr(Frob^e) for every e. The clock divides 6. Thus it determines every extension-field ternary figurate count once the fixed infinity curve's two-dimensional Frobenius polynomial is supplied.

The exact six-step table follows. The final column is the number of group elements realizing that row in the 36-element centralizer, not an asserted prime frequency.
```
r  M   M_1,M_2,M_3,M_4,M_5,M_6    order  count
3  7   7,7,7,7,7,7                  1      1
3  5   5,7,5,7,5,7                  2      3
3  4   4,4,7,4,4,7                  3      2
1  1   1,7,1,7,1,7                  2      9
1  2   2,4,-1,4,2,7                 6      6
1 -1  -1,7,-1,7,-1,7                2      3
0  1   1,1,7,1,1,7                  3      2
0 -1  -1,1,5,1,-1,7                 6      6
0 -2  -2,-2,7,-2,-2,7               3      4
```
In particular M alone is insufficient: M=1 can mean order 2 or 3, and M=−1 order 2 or 6. The actual root count repairs exactly that ambiguity. Alternatively M_1 and M_2 determine the same complete trace sequence; no additional marked graph read is needed.

## Geometric reason for the root-count mark
The three roots u of F(u)=t each give three actual lines: x+y=0,z=uw and its two coordinate permutations. These are distinct for smooth targets. Coordinate S3 permutes each marked triple transitively. The full 27-line action of this S3, by the finite computation below, consists of exactly three orbits of size three and three of size six. So the three named root triples are all the short orbits; the induced Frobenius permutation on them is exactly the permutation of cubic roots. Its number of fixed short orbits is r, not merely the number of fixed lines. 

The centralizer of coordinate S3 in W(E6) is actually S3×S3: its natural action on the three short orbits has a kernel K of order six, centralizer H of order six in the full 36-group, with K∩H=1. Both contain elements of order three and three involutions, hence both are S3. Their product exhausts the centralizer. One factor is the visible root permutation, the other is independent graph data. The representation character can be written 1+sgn(B)χ_std(A)+2χ_std(B), where B is the visible root factor and χ_std= (#fixed symbols)−1. The nine class pairs give the entire table. In particular all lines become rational over F_(p^6), which is a uniform statement for this symmetric smooth family, not for arbitrary cubic surfaces.

## Exhaustive finite replay
Use the exact line permutation generator and simultaneous-centralizer enumeration in https://github.com/eliottcassidy2000/math/commit/39859b1ae58dc1a4301ca227f4c9a21b7cf271b5 . Insert the following code inside its innermost loop immediately after cc is computed. It independently obtains the short orbit partition, kernel/complement and table; all relevant geometric S3 embeddings were proved conjugate there.

```js
let reached=new Set(),orbits=[];
for(let i=0;i<27;i++)if(!reached.has(i)){
  let o=[i];reached.add(i);
  for(let k=0;k<o.length;k++)for(let g of [a,b])
    if(!reached.has(g[o[k]])){reached.add(g[o[k]]);o.push(g[o[k]])}
  orbits.push(o);
}
let o3=orbits.filter(o=>o.length===3);
let rootPerm=g=>o3.map(o=>o3.findIndex(q=>q.includes(g[o[0]])));
let K=cc.filter(g=>rootPerm(g).every((x,i)=>x===i));
let H=cc.filter(g=>K.every(k=>comm(g,k)));
let table={};
for(let g of cc){
  let r=rootPerm(g).filter((x,i)=>x===i).length,seq=[],x=g;
  for(let i=0;i<6;i++){seq.push(tr(x));x=compose(g,x)}
  if(key(x)!==key(g))throw Error("order not dividing six");
  let k=r+","+tr(g),row=table[k]||{count:0,seq};
  if(row.seq.join()!=seq.join())throw Error("trace alias");
  row.count++;table[k]=row;
}
console.log(orbits.map(o=>o.length),K.length,H.length,
  K.filter(g=>H.some(h=>key(g)===key(h))).length,table);
```
The table also verifies the character formula by comparing each product of a K and H factor with their permutation types; the direct count of K depicts three involutions and two order-3 elements (same for H).

Independent direct histograms at p≤199 show all nine rows occur in the 8,272 smooth tetrahedral and octahedral targets. Counts in table order: 190,684,481,2068,1405,682,440,1402,920.

For extension degree e, N_3(t;F_(p^e))=p^(2e)+p^e(M_e−1)+T_(p^e), where the final elliptic trace satisfies T_(p^e)=T_p T_(p^(e−1))−p T_(p^(e−2)), starting T_0=2. This is exact finite-place information, not a proof of a global representation or BSD rank.

## Archive cross-bridges
The prior p=3 clock of 36 elements and marked 13/20 subtotal; the 3+1 hidden tetrahedral symmetry; and the Riemann two-Ferrers named/unlabeled comparison are three related but distinct perspectives: a group order, a short-orbit register, and an aggregation that loses actual information. Gauss's repaired 563 trace clock and the peer Wall S3 seam illustrate the same distinction between an observed trace and the faithful finite orbit. Here the actual marked root count repairs the trace aliases completely.
