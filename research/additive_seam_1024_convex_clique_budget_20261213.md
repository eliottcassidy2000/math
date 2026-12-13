# Convex clique budgets leave a ten-error bracket at 1024 rows

Starting from the [exact 512-row proof](https://github.com/eliottcassidy2000/math/blob/4d8811b5fff2623def968056b824e0d818ed1123/research/additive_seam_exact_512_recursive_fiber_caps_20261213.md), the unrestricted 1024-row bracket is **65,014–65,024**. Any board at or below the upper endpoint with no optimal affine half must have an exceptional direction with **358–368** bad fibers.

Use the same clean-fiber clique removal recurrence. For a selected w-clique with k outside vertices, write d_i for the number of neighbors each outside vertex has in the clique. The common-neighbor cap c_a on an a-subclique gives the stronger budget
    sum_i binom(d_i,a) <= binom(w,a)(c_a-w+a) = U_a.
This counts an outside vertex with many neighbors with multiplicity, rather than merely once. Since discrete binomial coefficients are convex, for a fixed degree sum the minimum left side is attained when the degrees differ by at most one. Specifically choose b as the largest integer in [a-1,w-1] with k binom(b,a) <= U_a. If b<w-1, the total adjacent count is at most k b + floor((U_a-k binom(b,a))/binom(b,a-1)); same expression is still an upper bound when b=w-1. Subtract from wk and maximize over a to bound cut misses. Use this stronger count at every clique removal.

At 1024 the caps from the 512 paper's general rank formulas are (32,32,8,8,2,0) for a=5,…,10. If no 512-half is optimal, all halves cost at least H=16164, so m<=M-4H. Because M is even and at least the half-averaged minimum, some direction has m>=64. The convex recurrence gives B_10(m)>65024 for 49<=m<=357, so this direction has m>=358 and M>=4H+358=65014. If there is an optimal 512-half, the matched join lower bound gives 65024; the rank-three quotient attains that value globally.

The remaining low-cost branch is not an arithmetic rounding issue. Its error mass must be split between sparse directions of at most 48 and heavy directions of at least 358. Controlling the coexistence of these two types is the next question.

```js
const C=(n,j)=>{let o=1;for(let i=1;i<=j;i++)o=o*(n-i+1)/i;return o};
const D=(n,r)=>{let a=Math.floor(n/r),b=n%r;return (r-b)*a*(a-1)/2+b*a*(a+1)/2;};
function model(r) {
 const q=2**r, max=r+(r%2), bad=2*r+1+(r%2), base=4;
 const cap=Object.fromEntries(Array.from({length:max-base},(_,i)=>{const j=i+base+1;return [j,Math.floor(Math.min(2**(r-(j-1-(j%2===0?1:0))-1),2**(2*r-(2*j-1)-(j%2===0?1:0)-1)))];}));
 const T=Array.from({length:max+1},()=>[]);for(let n=0;n<=q/2;n++){
  T[base][n]=D(n,base);
  for(let w=base+1;w<=max;w++){
   if(n<w){T[w][n]=T[w-1][n];continue}
   const k=n-w;
   let X=k;for(let a=base+1;a<=w;a++){let budget=C(w,a)*(cap[a]-w+a);let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}
   T[w][n]=Math.min(T[w-1][n],Math.max(D(n,w),X+T[w][k]));
  }
 }
 return {f:m=>m*(q/2+1-m)+2*(T[max][q/2-m]+D(m,bad)),cap};
}


const {f}=model(10);
let middle=Math.min(...Array.from({length:357-49+1},(_,i)=>f(i+49)));
if(middle<=65024)throw Error(middle);
console.log({middle,lower:4*16164+358,upper:8*128*127/2});
```
