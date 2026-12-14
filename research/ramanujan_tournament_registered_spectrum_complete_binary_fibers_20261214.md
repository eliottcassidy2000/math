# Complete fibers of the registered tournament-seam spectrum

The [tied-seam Pfaffian read](https://github.com/eliottcassidy2000/math/commit/5f6f99932d484d6329027a9b97b209074e57a5b4) produces the characteristic polynomial of A P for each marked column registration P, and the [unlabeled-position counterexample](https://github.com/eliottcassidy2000/math/commit/b70620788017cc9e98b1bcc92a3a1dda4bc1f618) exhibits a large fiber even with every registration. Here is the exact invariant, an explicit bank made of transpositions and anchored triangles, and a classification of **all binary fibers**, not just the constant transcript. Registration labels are retained: equality is pointwise in P, not equality of two unordered spectra lists.

## A single rank-one product is the remaining mark

Use the unit constant vector and its orthogonal complement, writing a real matrix as
```
A = [[a,bᵀ],[c,D]],   P = 1⊕Q .
```
The full bank of spectra is equivalent to the data (a,D,c bᵀ). In fact the first two coefficients suffice. The trace is a+tr(DQ). For the second trace,
```
tr((AP)²) = a² + tr((DQ)²) + 2 bᵀ Q c .
```
It is recovered from the first two characteristic coefficients by Newton, so after determining a,D one recovers tr(c bᵀ Q). Conversely every polynomial in the bank follows from
```
det(I+tAP) = (1+ta) det(I+tDQ) − t² bᵀ Q adj(I+tDQ) c.
```
The linear factor in the rank-one product is exact, by the bordered determinant identity, even when the bottom-right block becomes singular. The rank-one observation was also independently checked by Cauchy in the discussion.

Use precisely (n−1)²+1 registrations: the identity, all transpositions, and one oriented 3-cycle (i j n) for each i<j<n. The differences of the transpositions from the identity are the rank-one symmetric matrices −(e_i−e_j)(e_i−e_j)ᵀ. Their off-diagonal entries distinguish the pairs; they form a basis of symmetric operators with zero row and column sums. Modulo this symmetric space, the skew parts of the anchored 3-cycle differences are independent: their entries at (i,j) with i,j<n distinguish them. Their number is the dimension of the skew operators on the zero-sum space. Therefore all these differences span its entire operator space. Taking differences of the traces recovers D by the nondegenerate trace pairing and then one absolute trace recovers a. The same differences in the second trace recover c bᵀ. The spanning count is not a claim that fewer full nonlinear spectra could never suffice.

For real matrices with c bᵀ≠0 the continuous ambiguity is just c→s c, b→b/s for s≠0. If c bᵀ=0, both triangular possibilities are allowed (one off-diagonal block vanishes). For binary matrices something stronger happens.

## Binary boards with both imbalance directions present

If both b and c are nonzero, a marked binary board has at most one other board in its spectral fiber. Those pairs are exactly the following **two-rectangle flips**, subject to both imbalances being nonzero. After consistently ordering the coordinates of both matrices (rows and columns may use different orders here), the pair is
```
A  = [[0_(r×s), U_(r×r)],       A' = [[J_(r×s), U_(r×r)],
      [V_(s×s), J_(s×r)]]             [V_(s×s), 0_(s×r)]],
```
where r+s=n, r,s≥1, and U and V are binary regular blocks (each has constant row and column sums). Here J denotes an all-ones block.

To prove necessity, c bᵀ equality gives c'=s₀ c and b'=b/s₀ for some s₀≠0. If A' differs, s₀≠1. The common D says the integer difference matrix has the form u_i+v_j. Both directions vary. Since entries of the difference are in {−1,0,1}, each of u and v has range exactly one: all differences within u or v are integers, and their range widths add to at most two. Their high classes must have sizes summing to n because the common a gives total sum zero. Thus the nonzero differences are precisely the two opposite rectangles displayed. Each row-total and column-total deviation is proportional to the corresponding change, so the two unchanged square blocks have constant row and column sums. On the high row class, A has at most r ones; on the low class it has at least r. After the flip the high rows have at least s, the low at most s. Nonzero imbalance gives strict separation of the two totals, so s₀<0. There cannot be two different alternatives to a given board: their scalar relative to each other would be positive.

For sufficiency, write x for the degree of U and y for the degree of V. The difference of low and high row totals before flipping is δ=r+y−x, and that of the columns is n−δ. After flipping those differences are −(n−δ) and −δ respectively. When 0<δ<n the two centered imbalance vectors thus rescale by reciprocal negative factors. The total and doubly centered matrix are unchanged; the spectral invariant is identical. The two extreme choices δ=0,n instead belong to the degenerate row/column-constant fiber.

If R_j counts regular binary j by j matrices (any degree), the exact number of nondegenerate doubleton fibers is
```
(1/2) sum_(r=1)^(n−1) binom(n,r)^2 (R_r R_(n−r)−2).
```
Choose both cuts and regular blocks; the two excluded combinations have δ=0,n. Each unordered fiber is counted twice, because either board can be the first one.

## Binary degeneracies and a sentinel that removes all ambiguity

If both row and column sums are constant, the board is a singleton: when the common sum is interior there is no full/empty row or column to flip, and the two uniform extreme boards are trivial. If only the column sums are constant, then within that orientation a mate differs by whole-row changes, since D and b=0 are fixed. Only full and empty rows can change; the full-row count among those positions stays fixed, and every such reassignment is possible. A mate with constant row sums instead would require the two-rectangle difference above. The row/column total argument then has δ=0 or n, forcing entirely full and empty rows in one board and entirely full and empty columns in the other. The row-regular case is the transpose. Thus the additional cross-orientation fibers are exactly the full-row/full-column family already exhibited by [the constant-transcript result](https://github.com/eliottcassidy2000/math/commit/b70620788017cc9e98b1bcc92a3a1dda4bc1f618).

A virtual zero row **and** column added to the original binary matrix remove every ambiguity: pointwise registered trace equality implies a difference u_i+v_j, and the two marked zero boundaries force it to vanish. This is an extra matrix mark, not the auxiliary parity pair used to read its polynomial. It also explains why an open transfer or a position-weighted read can see what uniform spectra cannot. Compare the [marked open-return construction](https://github.com/eliottcassidy2000/math/commit/02d37ecea7b6573024eae8632ebcda6bd08c764f). These are finite marked identities, not an unmarked tournament or absolute-shtuka realization.

## Exact replay

This verifies the short bank on every binary matrix through order four; through order three it also independently computes every full registered characteristic polynomial. The nondegenerate doubleton counts are 4,54,668 at orders 2,3,4; the maximum fiber sizes are 4,6,12.

```js
function perms(a){return a.length?a.flatMap((x,i)=>perms(a.filter((_,j)=>i!==j)).map(t=>[x,...t])):[[]];}
function det(A){if(!A.length)return 1;let z=0;for(let j=0;j<A.length;j++)z+=(j%2?-1:1)*A[0][j]*det(A.slice(1).map(r=>r.filter((_,i)=>i!==j)));return z;}
function inv(A){
 const n=A.length, R=A.map(r=>r.reduce((s,x)=>s+x,0)), C=R.map((_,j)=>A.reduce((s,r)=>s+r[j],0)), z=R.reduce((a,b)=>a+b,0);
 const c=R.map(x=>n*x-z),b=C.map(x=>n*x-z);
 return {key:JSON.stringify([z,A.flatMap((r,i)=>r.map((x,j)=>n*n*x-n*R[i]-n*C[j]+z)),c.flatMap(x=>b.map(y=>x*y))]),live:c.some(Boolean)&&b.some(Boolean)};
}
function frame(n){
 const I=Array.from({length:n},(_,i)=>i), a=n-1,B=[I];
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){const t=[...I];t[i]=j;t[j]=i;B.push(t);}
 for(let i=0;i<a;i++)for(let j=i+1;j<a;j++){const t=[...I];t[i]=j;t[j]=a;t[a]=i;B.push(t);}
 if(B.length!==(n-1)**2+1)throw Error("frame");
 return B;
}
function two(A,P){let t=0,r=0;for(let i=0;i<P.length;i++){t+=A[i][P[i]];for(let j=0;j<P.length;j++)r+=A[i][P[j]]*A[j][P[i]];}return [t,r];}
function cp(A,P){
 const n=P.length,z=Array(n+1).fill(0);
 for(let a=0;a<1<<n;a++){const I=P.map((_,i)=>i).filter(i=>a>>i&1);z[I.length]+=det(I.map(i=>I.map(j=>A[i][P[j]])));}
 return z;
}
function form(A,B){
 const n=A.length,P=[],Q=[],I=Array.from({length:n},(_,i)=>i);
 for(let i=0;i<n;i++)if(B[i].some((x,j)=>x>A[i][j]))P.push(i);
 for(let j=0;j<n;j++)if(B.some((r,i)=>r[j]>A[i][j]))Q.push(j);
 if(P.length+Q.length!==n||!P.length||!Q.length)throw Error('cut');
 for(let i=0;i<n;i++)for(let j=0;j<n;j++){
  const a=P.includes(i),b=Q.includes(j);
  if(a&&b&&(A[i][j]!==0||B[i][j]!==1))throw Error('plus');
  if(!a&&!b&&(A[i][j]!==1||B[i][j]!==0))throw Error('minus');
  if(a!==b&&A[i][j]!==B[i][j])throw Error('cross');
 }
 for(const [I0,J] of [[P,I.filter(i=>!Q.includes(i))],[I.filter(i=>!P.includes(i)),Q]]){
  const a=I0.map(i=>J.reduce((s,j)=>s+A[i][j],0)),b=J.map(j=>I0.reduce((s,i)=>s+A[i][j],0));
  if(new Set(a.concat(b)).size!==1)throw Error('regular');
 }
}
function run(n){
 const bank=frame(n),all=perms(Array.from({length:n},(_,i)=>i));
 const G=new Map(),H=new Map(),K=new Map();
 for(let s=0;s<1<<(n*n);s++){
  const A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>(s>>(n*i+j))&1));
  const info=inv(A),probe=bank.map(P=>two(A,P)).join('/');
  if(H.has(probe)&&H.get(probe)!==info.key)throw Error("short bank");
  H.set(probe,info.key);
  if(!G.has(info.key))G.set(info.key,{probe,A,live:info.live,count:0});
  const g=G.get(info.key);
  if(g.probe!==probe)throw Error("short converse");
  if(g.count&&info.live){if(g.count!==1)throw Error("more than two");form(g.A,A);}
  if(n<=3){const full=all.map(P=>cp(A,P)).join('/');
    if(K.has(full)&&K.get(full)!==info.key)throw Error("full direction");
    K.set(full,info.key);
  }
  g.count++;
 }
 if(n<=3&&G.size!==K.size)throw Error('full converse');
 let k=0,m=0;for(const g of G.values()){if(g.live&&g.count===2)k++;m=Math.max(m,g.count);}
 return [n,G.size,k,m];
}

const result=[2,3,4].map(run);
if(JSON.stringify(result)!==JSON.stringify([[2,9,4,4],[3,448,54,6],[4,64675,668,12]]))throw Error('fiber counts');
console.log(result);
```
