# Ordered Frobenius clusters: exact finite-precision sliding gluing

[The Frobenius cluster Smith calculation](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/research/heraclitus-bsd-joint-frobenius-graph-smith-clusters.md) computes the cost of a single section on all graphs. The older [absolute-shtuka sliding ledger](https://github.com/eliottcassidy2000/math/blob/af5883368905d7d43530cb9224b5b6d4546f53dc/research/absolute-shtuka-pairwise-sliding-newton-smith-ledger.md) shows why arbitrary marked arrangements can require more than consecutive tests. The ordered Frobenius cluster admits an exact intermediate law, including reductions where different local sections need not have been chosen compatibly.

Let R be a DVR, t a uniformizer and a_0,…,a_(n−1) distinct nodes with v(a_j−a_i)=e_i for i<j, where 0<e_0<e_1<⋯<e_(n−2). In particular a_i=t^(e_i) works; higher-order changes that preserve these distances are also allowed. Write I for the image of R[X] on all n nodes, and S_b for assignments interpolating over R on every consecutive window of b nodes (2≤b≤n). Subscript N will denote the reduced **image** in (R/t^N)^n.

For i=0,…,n−1 put r_i=min(i,b−1),
```
s_i = sum_{h=i−r_i}^{i−1} e_h,
g_i = sum_{h=0}^{i−1} e_h,
E_i = g_i−s_i.
```
Then:

- Testing local interpolation separately modulo t^N on the n−b+1 consecutive windows gives **exactly** (S_b)_N. The same condition is obtained by testing every b-subset.
- The quotient of those assignments by reductions of genuine global interpolants has precise cyclic factors
```
 (S_b)_N / I_N ≅ direct sum_i R / t^min(E_i, max(0,N−s_i)).
```
Zero factors are omitted. Sorting is optional. This is finite-precision image comparison; it is not a statement about equality of all lift fibers or about the arithmetic section modules of the rank manuscript.

## Overlaps and the finite lift

Use divided differences D(j,r) on nodes j,…,j+r. An integral basis of tests on the sliding lattice consists of the first orders at the left edge and every consecutive divided difference of order b−1; equivalently row i takes the difference of order r_i ending at i. Indeed the recurrence D(j+1,r−1)=D(j,r−1)+(a_(j+r)−a_j)D(j,r) propagates integrality to every lower row. This also works with b−1 in place of b.

A skipped subset gives no additional condition over R. If y lies between the end nodes of the subset in the declared ordering, its divided difference is a linear combination of the two subsets obtained by replacing one endpoint with y. The coefficients are (y−x_0)/(x_r−x_0) and (x_r−y)/(x_r−x_0), both integral by the distance law. Induct on the span for each order. Over R, n−b+1 checks are minimal: take the first differences zero and prescribe each consecutive order-(b−1) difference independently in t^(-1)R/R. All lower rows are integral because every node difference is divisible by t; any single b-subset adds at most one constraint on this torsion space. No claim of minimality at every finite N is needed here.

Now multiply row i by t^s_i, obtaining T_i. The denominators in the Lagrange divided-difference formula all have valuation at most s_i, with equality at the last node. Thus the T_i form an integral lower-triangular change of coordinates with unit diagonal. On a single window the same argument with its own prefix rows gives the clipped divisibility constraints modulo t^N. In particular each integral basis test for S_b can be read in one consecutive window, and independent triangular coordinates lift all these clipped divisibilities at once. This proves the finite lift statement; after lifting, the integral skipped-subset argument proves the finite all-subset statement too. One cannot simply divide by a nonunit in the reduced ring.

## Where the hidden digits sit

In unscaled divided-difference coordinates, the image of the monic Newton basis N_i(X)=∏_{h<i}(X−a_h) is a lower triangular matrix. Its i-th column has common factor t^E_i and exactly that valuation on the diagonal. To see the lower bound in row j≥i, the product rule distributes r_j differences among the i linear factors. The remaining i−r_j factors are evaluated at indices at least j−r_j≥i−r_j; if i<r_j the bound E_i=0 is automatic. At most one of each smaller exponent e_h can occur, so the total is at least the sum of the first i−r_j exponents. At j=i, all Newton values but the last vanish and cancellation of the last r_i factors gives equality. For j≥i and i≥b−1 one has r_j=r_i, and if i<b−1 then E_i=0. Dividing by the column factors therefore leaves a unit lower-triangular matrix L (meaning the diagonal entries are units).

The kernel of reduction in the S_b coordinates is the product lattice t^max(0,N−s_i)R, because the scaled T_i were unimodular on R^n. The s_i are nondecreasing, so every lower-triangular integral automorphism and its inverse preserve that lattice. Apply L^(-1). The two image lattices are now simultaneously diagonal for this quotient, giving the stated minima. This is the step that distinguishes finite clipping from merely quoting the integral Smith factors.

**Five-graph example.** Depths 1,2,4,8,16 and b=3 give s=(0,1,3,6,12) and E=(0,0,0,1,3). Three consecutive triples replace all ten; the integral hidden factors are t and t³. The second factor is invisible through precision 12, then comes in one digit at a time and is fully visible at 15. The vector (0,0,0,0,t^12) passes all triples but requires a last global coefficient of valuation −3. The binary replay independently constructs local evaluation images and dual constraints, rather than implementing the formula.

```js
function replay(){
function span(vecs){const h=new Map();for(let x of vecs)while(x){let i=x.toString(2).length-1;if(h.has(i))x^=h.get(i);else{h.set(i,x);break;}}return [...h.values()];}
function orth(n,vecs){
 const h=span(vecs);const pv=new Set(h.map(x=>x.toString(2).length-1));
 return Array.from({length:n},(_,i)=>i).filter(i=>!pv.has(i)).map(i=>{let x=1n<<BigInt(i);for(const v of h.slice().sort((a,b)=>a<b?-1:1)){let t=x&v;let p=0;while(t){t&=t-1n;p^=1;}if(p)x|=1n<<BigInt(v.toString(2).length-1);}return x;});
}
function bags(n,k){if(!k)return [[]]; const ret=[];for(let j=k-1;j<n;j++)for(const w of bags(j,k-1))ret.push([...w,j]);return ret;}
function evals(e,N){const out=[];for(let p=0;p<e.length;p++)for(let t=0;t<N;t++){let x=0n;e.forEach((u,i)=>{if(p*u+t<N)x|=1n<<BigInt(i*N+p*u+t);});out.push(x);}return out;}
let runs=0;const sample=[];
for(const e of [[1,2,4,8,16],[1,2,3,4],[2,3,5,7,11],[2,4,9]])for(let b=2;b<=e.length;b++)for(let N=1;N<=22;N++){
const n=e.length, full=n*N-span(evals(e,N)).length,r=i=>Math.max(0,i-b+1);
const s=e.map((_,i)=>e.slice(r(i),i).reduce((a,b)=>a+b,0)),E=e.map((_,i)=>e.slice(0,r(i)).reduce((a,b)=>a+b,0));
const pred=s.reduce((z,x)=>z+Math.min(x,N),0),hidden=s.reduce((z,x,i)=>z+Math.min(E[i],Math.max(0,N-x)),0);
const masks=bags(n,b),rows=[];
for(const w of masks)for(const x of orth(b*N,evals(w.map(i=>e[i]),N))){
let y=0n;w.forEach((j,i)=>{const mask=(1n<<BigInt(N))-1n;y|=((x>>BigInt(i*N))&mask)<<BigInt(j*N);});
rows.push([y,w.at(-1)-w[0]===b-1]);}
const windows=span(rows.filter(x=>x[1]).map(x=>x[0])).length, all=span(rows.map(x=>x[0])).length;
if(pred!==windows||windows!==all||all+hidden!==full)throw Error([e,b,N,pred,windows,all,full,hidden]);
if(e.length===5&&e[0]===1&&b===3&&[8,12,13,14,15,20].includes(N))sample.push([N,pred,full,hidden]);
runs++;
}
return {runs,sample};
}
console.log(replay());
```
