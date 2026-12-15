# Exact three-cut packing for every all-self or 4+4+4 stock

The [common-type all-self calculation](https://github.com/eliottcassidy2000/math/blob/main/research/ramanujan_det_cover_all_self_interior_two_tail_cuts.md) does not actually need a common label. Give every line six visits in each self family and none in the mixed family, **or** give every line four visits in each of the three families. For either fixed profile, all stock vectors and all three sheet totals are governed by three cut inequalities and two relative parities. This does not require that each row's sheet word be given, and it does not apply when arbitrary odd visit counts or variable per-line family profiles are required.

## Statement

In each family separately translate the most frequent label to zero in F₂²; even row length makes this leave every row's XOR unchanged. Write C_g for the aggregate translated stock of nonzero label g over all families. For each pair of sheets i,j let χ_ij be the nonzero character that detects disagreement between them. Then for positive totals a_i∈[0,h] the exact test is
```
|a_i−a_j| ≤ Σ_(χ_ij(g)=1) C_g,
a_i+a_j ≡ Σ_(χ_ij(g)=1) C_g mod 2.
```
The third congruence is the sum of the first two over F₂. The cut has only a nonzero side, unlike the [all-mixed unrestricted row theorem](https://github.com/eliottcassidy2000/math/blob/39ac687cec7ea84c306ae1ec7569bc0df2abe9fe/research/determinant-cover-all-mixed-interior-tail-packing.md): the present construction has an abundant zero within every family, so that side cannot run short.

## Reserve directions, then recover the family names

Necessity follows from counting and summing disagreements. Choose nested positive tails for the three sheet totals. Only two nonzero relative types g,g' appear among their rows; say they occur x and y times, with third nonzero label g''. Start by reserving a single g on each type-g row and a single g' on each type-g' row. The three cuts read
```
x≤C_g+C_g'',   y≤C_g'+C_g'',   x+y≤C_g+C_g'.
```
If g is short, replace the deficient g reservations by pairs (g',g''); the first and third cuts pay for them. The symmetric case is identical, and the last cut prevents both shortages. The unused counts of the three nonzero labels have the same parity by the two relative congruences. If all are odd, flip any nonzero row's reservation between its singleton and the complementary pair; the labels to be added all have positive unused stock. If all rows have zero relative type, put all three nonzero labels in one row instead. This leaves every unused count even. Height zero is trivial.

For each nonzero g independently recover the family names on its row parity vector. Initially assign one copy on each selected row to any family with remaining g stock (each allocated row is distinct). This is possible by the aggregate cut just constructed. The family column sums have the correct total parity, so the set of wrong-parity families has even size. Pair them: if one has a reserved copy, transfer one of its copies to the other at the same row; the recipient has a free unit of stock because its count has the wrong parity. If both have zero count, put one copy from each on any single row. This preserves the row parity and finishes both family parities. Before this correction each not-yet-repaired family's reservations remain disjoint from the other not-yet-repaired families for that label, so a transfer never creates a duplicate in the recipient cell. Thus each family-row-label cell is still a single bit. Run this independently for all labels.

In each row and family, reserve one zero exactly when its number of nonzero reservations is odd. A self family after translation has at most two nonzero label types, so uses at most two slots after rounding up; the mixed family reserves at most four. The leading zero stock is at least h: a self family of height h has at least 4h slots over three labels, and the 4+4+4 mixed family has 4h slots over four labels. All residual family-label counts and per-row capacities are even, since assigned g counts have the stock parity and each family has even length. Fill with identical pairs separately in each family. This preserves the sheet words and all family capacities. The [general positive mask test](https://github.com/eliottcassidy2000/math/blob/6c569d480e32ede605b5a9c7299aa427931da771/research/determinant-cover-positive-packing-with-self-node-visits.md) provides the more general setting; here the marked reserves supply an explicit integral solution without enumerating masks. As in the [Ferrers norm-one card](https://github.com/eliottcassidy2000/abstract-structures/blob/9e8e7697b747c009cc1dfc57f89b088a2bc3daa1/abstract-concepts/zeckendorf-ferrers-norm-one-signed-section-probes.md), retaining local names is essential to proving a move preserves the projected relation. These are positive combinations of transported test classes, not effectivity claims on the pinned surface.

## Exact check for arbitrary all-self stocks

The direct generator works with original, untranslated label counts in both families. The same argument above covers 4+4+4.

```js
function cut(X,Y,A,h){let s=[0,0,0,0];for(const P of [X,Y]){let t=0;for(let i=1;i<4;i++)if(P[i]>P[t])t=i;for(let i=0;i<4;i++)s[i^t]+=P[i];}
 const u=[s[1]+s[3],s[2]+s[3],s[1]+s[2]];
 return [[0,1],[0,2],[1,2]].every(([a,b],i)=>Math.abs(A[a]-A[b])<=u[i]&&((A[a]+A[b]+u[i])&1)===0);
}
function exact(X,Y,h){
 let Tx=0,Ty=0;for(let i=1;i<4;i++){if(X[i]>X[Tx])Tx=i;if(Y[i]>Y[Ty])Ty=i;}
 function splits(z,T){let a=[];let [p,q]=[1,2,3].filter(i=>i!==T);for(let j=0;j<=Math.min(z[p],6);j++)for(let k=0;k<=Math.min(z[q],6-j);k++)if(z[T]>=6-j-k){let x=[0,0,0,0];x[p]=j;x[q]=k;x[T]=6-j-k;a.push(x);}return a;}
 const A=new Set;
 function go(x,y,i,c){if(i===h){A.add(c.join(","));return;}
 for(const a of splits(x,Tx))for(const b of splits(y,Ty)){
  let z=0;for(let j=1;j<4;j++)if((a[j]+b[j])&1)z^=j;
  for(let w of [0,1]){const v=[w,w^(z&1),w^(z>>1)];
   go(x.map((s,k)=>s-a[k]),y.map((s,k)=>s-b[k]),i+1,c.map((s,k)=>s+v[k]));}
 }}
 go(X,Y,0,[0,0,0]);return A;
}
let seed=876,q=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>16)%n;
let checks=0;
for(let h of [1,2,3])for(let t=0;t<80;t++){
 const make=()=>{let a=q(6*h+1),b=q(6*h-a+1),z=[a,b,6*h-a-b];let k=q(3);return [0,...z.slice(k),...z.slice(0,k)];};
 const X=make(),Y=make(),got=exact(X,Y,h);
 for(let i=0;i<=h;i++)for(let j=0;j<=h;j++)for(let k=0;k<=h;k++){let A=[i,j,k];if(got.has(A.join(","))!==cut(X,Y,A,h))throw Error([X,Y,A,h]);checks++;}
}
console.log(checks); // 7920
```
