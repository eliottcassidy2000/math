# Exact unrestricted 2048-row additive seam: 261,120

The [two clean graphs](https://github.com/eliottcassidy2000/math/blob/629a420b39a18ba5a52d95ddab245fc22625c1a9/research/additive_seam_exact_1024_double_convex_caps_20261213.md) admit a sharper cap on the bad-fiber side: use one marked partner in addition to one representative from each fiber. This factor of two, applied starting at 256, closes 2048 rows.

For an a-clique of clean bad fibers, anchor one representative at zero (translate the lifts) and let x_i be the other a−1 representatives, and v the partner of zero. Then v≠0, Q(v)=0, and B(v,x_i)=0 because the representative x_i is good to both zero and v. A common neighboring row w must satisfy B(w,v)=0 and B(w,x_i)=1. For odd a the Gram matrix of the x_i is nonsingular, so v is not in their span. For even a, if the x_i are dependent there is no neighboring row (summing the odd number of required pairings gives a contradiction); otherwise the radical of their span consists of 0 and R=Σx_i. If v=R the requirements are again inconsistent. In all remaining cases B(w,v)=0 is a genuinely independent extra constraint. When 4 divides a, translation by R still respects B(w,v)=0 and flips Q(w), just as in the earlier proof. Thus after division by two for the two rows per common fiber, the bound becomes floor(2^(2r−a−1−1_(4|a))).

Use the existing convex, recursively induced clique bound in both clean graphs. With nonoptimal half floor H, the maximal occupied direction has m≥ceil(2H/(q/2−1)), and the previous recurrence bounds M below by max(4H+m, B_r(m), q/2+2+ceil[8(q/2−1)H/q]−2m). Starting with the established 128-row nonoptimal floor 976, the minima in the branch with no optimal half at orders 256,512,1024,2048 are respectively 4000,16188,65121,261218. Round up to even as needed. The optimal-half second-gap theorem gives the larger lower bound in the other nonoptimal branch at each stage. In particular no 2048-row board at or below 261120 can avoid an optimal half; the matched-join lower bound then gives 261120 and the rank-three pullback attains it. Equality joins the two optimal halves into eight parallel affine eight-flats. The same calculation bounds the first nonoptimal cost by at least 261218, not necessarily attained.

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
 const K=Array.from({length:bad+1},()=>[]),jb=10;
const jc=a=>{let cap=2**(2*r-(a-1)-(a%4===0?1:0)-2);return Math.floor(cap);};
for(let n=0;n<=q/2;n++){K[jb][n]=D(n,jb);for(let w=jb+1;w<=bad;w++){let v=K[w-1][n];if(n<w){K[w][n]=v;continue;}let k=n-w,X=k;for(let a=jb+1;a<=w;a++){let budget=C(w,a)*(jc(a)-w+a);if(budget<0){X=Infinity;break;}let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}K[w][n]=Math.min(v,Math.max(D(n,w),X+K[w][k]));}}
return {f:m=>m*(q/2+1-m)+2*(T[max][q/2-m]+K[bad][m]),cap};
}


function floor(r,H){
 let q=2**r,f=model(r).f,best=Infinity;
 for(let m=Math.ceil(2*H/(q/2-1));m<=q/2;m++)
   best=Math.min(best,Math.max(4*H+m,f(m),q/2+2+Math.ceil(8*(q/2-1)*H/q)-2*m));
 return best;
}
const values=[[8,976],[9,4000],[10,16188],[11,65122]].map(([r,H])=>floor(r,H));
if(values.join()!=[4000,16188,65121,261218].join())throw Error(values);
```
