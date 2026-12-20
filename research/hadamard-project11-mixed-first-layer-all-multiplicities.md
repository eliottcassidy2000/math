# Every mixed first Smith layer reduces to finite Pascal rectangles

The [one-divisible-step count](https://github.com/eliottcassidy2000/math/blob/6b7be76f16122fe1698665c99adc55cf13a782bd/research/hadamard-project11-mixed-depth-first-smith-layer.md) extends to any number of unit and divisible steps in a single integral polynomial direction. The first layer is exactly computable from Pascal submatrices of size at most p, independently of the truncation cutoff. This remains the ordinary polynomial model, not a higher Witt-coordinate statement.

Let u be the number of unit steps, v the number of divisible steps, and s the sum of the divisible-step valuations. After stripping p^s and the triangular units, the operator is Delta^u D^v. The multiplicity at valuation exactly s is its mod-p rank. If u≥p or v≥p, this multiplicity is zero. Below, 0≤u<p and 1≤v<p; v=0 is the pure Pascal formula.

## Exact count

Put z=x^p−x, w=x^p and H=N−u, where N is the strict cutoff. The dimension of im(Delta^u) is the number of pairs (j,e) with 0≤e<p−u and pj+e<H. Subtract from that number the following quantity:
```
for b≥0 with p² b<H:
  R_b = {(j,f): 0≤j<p, 0≤f<v, p²b+pj+f<H}
  For each t, take source indices j of (j,t−j) in R_b,
  and target indices i of (i,t−(p−u)−i) in R_b.
  Form M_b,t[i,j] = binom(p−u,j−i), zero outside range.
  Contribution = number of source indices − rank_Fp(M_b,t).
```
Sum these contributions over b and t. All but at most one of the nonempty R_b are full copies of the same p×v rectangle. Thus for a fixed p,u,v the result as a function of N needs one full block calibration and one partial lookup, not Gaussian elimination growing with N. In particular its dependence on the number of complete p² blocks is exactly linear.

## Why the reduction holds

On degree <H, the image of Delta^u from degree <N is exactly ker(Delta^(p−u)): in the basis z^j binom(x,e), Delta only lowers e, with coefficient one. Hence the intersection to subtract is ker(Delta^(p−u)) on ker(D^v) in degree <H.

Since D(w)=0, the derivative kernel has basis x^f w^a with f<v; the remaining coefficients in the p-basis differentiate injectively. Replace this basis by
```
z^(pb) binom(w,j) binom(x,f), 0≤j<p, 0≤f<v,
```
using w^p−w=z^p and triangularity in the ordinary degree. The b-block is exactly R_b. On it translation is (1+J)(1+F), where J lowers j and F lowers f with coefficient one. Write U=1+F. The invertible map that applies U^(−j) on column j preserves the weighted truncation and conjugates JU+F to J+F: the conjugation cancels U on each step from j to j−1. Thus the remaining kernel is that of (J+F)^(p−u) on the marked rectangle. Split domain and codomain by the unweighted anti-diagonal j+f, giving the displayed binomial matrices.

This method includes both extreme cases already seen in the seminar: v=1 gives the invariant-intersection count, and v=p−1 gives a second Pascal clock in x^p. It computes exactly the *first* mixed Smith layer; higher valuations still require integral rather than mod-p comparison.

## Independent replay

Exact monomial reduction checks 2,870 combinations of p, cutoff and step counts against the rectangle ranks.

```js
const rank=(M,p)=>{
 const A=M.map(x=>x.slice());let r=0;
 for(let j=0;j<(A[0]?.length??0)&&r<A.length;j++){
  let i=r;while(i<A.length&&!A[i][j])i++;
  if(i===A.length)continue;[A[r],A[i]]=[A[i],A[r]];
  for(i=r+1;i<A.length;i++){const c=A[i][j],b=A[r][j];if(c)for(let l=j;l<A[i].length;l++)A[i][l]=(b*A[i][l]-c*A[r][l]+p*p)%p;}r++;
 }return r;
};
function check(p,N,u,v){
 const C=Array.from({length:Math.max(N,p+1)},(_,j)=>Array(Math.max(N,p+1)).fill(0));C[0][0]=1;
 for(let j=1;j<C.length;j++)for(let i=0;i<=j;i++)C[j][i]=(C[j-1][i]+(C[j-1][i-1]??0))%p;
 let A=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>{
  if(j-i!==v)return 0;
  let a=1;for(let s=0;s<v;s++)a=a*(j-s)%p;return a;
 }));
 for(let rr=0;rr<u;rr++)A=A.map((_,i)=>A[i].map((_,j)=>A.reduce((s,row,l)=>l>i?(s+C[l][i]*row[j])%p:s,0)));
 const image=Array.from({length:N},(_,j)=>j).filter(j=>j+u<N&&j%p<p-u).length;
 let intersection=0;
 for(let b=0;b*p*p<N-u;b++){
  const G=[];
  for(let j=0;j<p;j++)for(let f=0;f<v;f++)if(b*p*p+p*j+f<N-u)(G[j+f]??=[]).push(j);
  for(let q=0;q<G.length;q++){
   const S=G[q]??[],O=G[q-(p-u)]??[];
   intersection+=S.length-rank(O.map(i=>S.map(j=>C[p-u][j-i]??0)),p);
  }
 }
 const exact=rank(A,p);
 if(image-intersection!==exact)throw Error([p,N,u,v,image-intersection,exact]);
}
let checks=0;for(const p of [2,3,5,7])for(let N=2;N<=42;N++)for(let u=0;u<p;u++)for(let v=1;v<p;v++){check(p,N,u,v);checks++;}
console.log(checks);
```
