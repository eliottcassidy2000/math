# Exact unrestricted 1024-row seam: 65,024

The [convex clique budget](https://github.com/eliottcassidy2000/math/blob/9c1d3a1e4f1128179a16fa10973981294dc0b5f7/research/additive_seam_1024_convex_clique_budget_20261213.md) tightens the clean graph on good fibers. Apply it to the clean graph on **bad** fibers too, instead of using only Turán there. This closes the remaining ten-error gap.

For an a-clique in the bad-fiber clean graph, choose one representative from each fiber. Their lifts form a good row clique. Anchor it and use its a−1 differences in the 2r-dimensional polar space. Their off-diagonal-one Gram matrix is nonsingular for odd a, and for even a its only prospective dependence is their sum R. In the dependent case R=0, the odd number of pairings B(w,x_i)=1 is inconsistent, so there is no common neighboring row. Otherwise the a−1 independent equations leave 2^(2r−a+1) possible rows. If a is divisible by four, Q(R)=a(a−1)/2=0 mod 2 and translation by R toggles Q(w), since B(w,R)=1. This halves the row bound. Every common neighboring fiber contributes both distinct rows, because clean means all four joining comparisons are good. Thus use the cap floor(2^(2r−a−1_(4|a))) on fibers (subtract a for the count of equations and the division by two).

Starting from Turán for clique cap ten, apply the same recursive convex exterior budget to this second graph. With H denoting a common lower bound on the two affine halves when neither is optimal, the total is bounded below by max(4H+m, B_r(m), q/2+2+ceil[8(q/2−1)H/q]−2m) for direction count m. Some direction has m≥ceil(2H/(q/2−1)), by averaging the affine-half counts, then the direction counts. At q=512 and H=3996 the integer minimum of this bound is 16170, improving the nonoptimal 512 floor. The branch containing an optimal 256-half has next cost at least 16128+192 by the sharp optimal-half gap, so 16170 is the unconditional nonoptimal floor. At q=1024 and H=16170 the corresponding minimum is 65046, excluding all candidates at or below 65024 that have no optimal half. An optimal half forces 65024 by the matched join; it is attained by the three-bit pullback. Equality joins two optimal halves into eight parallel affine seven-flats. The 65046 figure is also a lower bound on the first nonoptimal cost here, not a claim of attainment.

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
const jc=a=>{let cap=2**(2*r-(a-1)-(a%4===0?1:0)-1);return Math.floor(cap);};
for(let n=0;n<=q/2;n++){K[jb][n]=D(n,jb);for(let w=jb+1;w<=bad;w++){let v=K[w-1][n];if(n<w){K[w][n]=v;continue;}let k=n-w,X=k;for(let a=jb+1;a<=w;a++){let budget=C(w,a)*(jc(a)-w+a);if(budget<0){X=Infinity;break;}let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}K[w][n]=Math.min(v,Math.max(D(n,w),X+K[w][k]));}}
return {f:m=>m*(q/2+1-m)+2*(T[max][q/2-m]+K[bad][m]),cap};
}


function floor(r,H){
 let q=2**r,f=model(r).f,best=Infinity;
 for(let m=Math.ceil(2*H/(q/2-1));m<=q/2;m++)
   best=Math.min(best,Math.max(4*H+m,f(m),q/2+2+Math.ceil(8*(q/2-1)*H/q)-2*m));
 return best;
}
if(floor(9,3996)!==16170||floor(10,16170)!==65046)throw Error("census");
```
