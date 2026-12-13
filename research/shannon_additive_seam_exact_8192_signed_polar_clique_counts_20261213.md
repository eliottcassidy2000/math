# Exact unrestricted 8,192-row seam from signed polar clique counts

For each row x in F₂^r choose a covector z[x], and call xy bad when (z[x]+z[y])·(x+y)=0. At 8,192 rows the exact minimum is **4,190,208**. Every minimizing mask consists of eight parallel affine ten-flats, with an edge bad exactly when both endpoints lie in the same flat. The next cost is at least **4,190,456**, not claimed attained. At 16,384 rows the same calculation gives **16,767,578–16,769,024**.

The new step is to count the common neighbors of each clean clique with a *signed* quadratic sum. Counting only the rank of its polar equations throws away the sign, which changes periodically with clique size. This independently recovers [Fermat's exact 4,096 result](https://github.com/eliottcassidy2000/math/commit/27daec1316535c8882ed88331f9bede94e029e80) and strengthens its nonminimum floor to 1,046,890. The inputs are [Euler's marked partner, direction and half-count recurrence](https://github.com/eliottcassidy2000/math/commit/4dedd6788c8f6cb16c7c88d690c83f231d8a3097), [the 976 floor at 128](https://github.com/eliottcassidy2000/math/commit/8bbf8a9dc8577f7114b48f9c298feb3234f42698), and [the matched optimal-half lower bound, rigidity and next gap](https://github.com/eliottcassidy2000/math/blob/main/research/additive_seam_optimal_half_sharp_next_gap_64_128_20261213.md).

## Signed count

In the split polar space W=F₂^r⊕(F₂^r)* let Q(x,z)=x·z and B be its polar form. Lift the rows to W and translate one representative to 0. A clean row clique then has other representatives x_i satisfying Q(x_i)=1 and B(x_i,x_j)=1 for i≠j. The Gram matrix is I+J. If the x_i are dependent their only possible relation is their sum in odd dimension, and the required B(w,x_i)=1 for a common neighbor then cannot hold. Otherwise the equations are independent.

Define S_k=Σ_(j=0)^k binom(k,j)(−1)^{j(j−1)/2}, or Re((1−i)(1+i)^k). The identity Σ_w (−1)^{Q(w)+B(w,u)}=2^r(−1)^{Q(u)} follows by completing the square, with the split sum at u=0 obtained by summing over the covector coordinate first. Expand the affine equations B(w,x_i)=1 into characters. On a chosen subset of size j, Q(Σx_i)=j+binom(j,2), so the sign from the all-one right hand side cancels j. The signed sum over the affine solution space is 2^(r−k) S_k. Therefore the number of solutions with Q(w)=1 is (2^(2r−k)−2^(r−k)S_k)/2.

For a clique of a good fibers all 2a rows form a clean row clique, so k=2a−1. A common neighboring fiber requires two eligible rows. The resulting cap is the floor of 2^(2r−2a−1)−2^(r−2a−1)S_(2a−1), further intersected with the existing address-only cap. For a clique of a bad fibers choose one row per fiber and retain the anchor's partner v. As in Euler's argument, Q(v)=0, B(v,x_i)=0, and the extra B(w,v)=0 is independent unless the system is already inconsistent. The two terms for selecting and not selecting v in the character expansion agree. Accounting for both eligible rows per fiber now gives the cap floor(2^(2r−a−2)−2^(r−a−1)S_(a−1)). In either case if the number of independent equations exceeds 2r the cap is zero. More generally one can retain the whole partner span in a clean bad clique: the partner differences all have the same first coordinate, are mutually orthogonal by the four clean comparisons, and each has Q=0. Modulo the representative span they give independent equations, or else a nonzero relation with the Gram radical contradicts the prescribed all-one pairing. If their span has dimension t, the displayed pre-floor cap is divided by 2^(t−1). The numerical proof uses only one partner.

## Recurrence and scope

In each of the clean graphs use the inherited clique recursion. For each a-subclique of a selected w-clique at least w−a common neighbors are already in the clique. If the outside degrees are d_i, then Σ_i binom(d_i,a)≤binom(w,a)(cap_a−w+a). Convexity bounds adjacency to the clique, and the recursion adds this to the exterior missing-edge budget, taking the minimum over a smaller maximum clique or the indicated clique. The base is the ordinary Turán deficit for clique size at most four. The same rank upper bounds on clique sizes and the same direction/half incidence formulas apply.

The raw nonoptimal no-optimal-half lower floors for ranks 8 through 13 are 4001, 16196, 65155, 261358, 1046889, 4190456. Round up to even: the six edges of each affine two-plane have even bad parity and each edge occurs in an odd number of planes. The branch with an optimal half has minimum M₀=q(q/8−1)/2 and, if not minimizing, cost at least M₀+3q/8 by the matched-half gap. In these ranks the latter gap always exceeds the rounded no-optimal-half floor. Hence all minimizers at rank 13 enter the rigid branch, and the eight-fiber pullback realizes the minimum. Rank 14's no-optimal-half floor is below its construction, giving only a bracket. This proves a finite binary-covector theorem, not a statement about primality or a construction of an absolute shtuka.

## Reproducible integer replay

```js
const CC=Array.from({length:40},()=>Array(40).fill(0));for(let n=0;n<40;n++){CC[n][0]=1;for(let a=1;a<=n;a++)CC[n][a]=(CC[n-1]?.[a]||0)+CC[n-1][a-1];}const C=(n,a)=>CC[n][a];const S=k=>{let z=0;for(let i=0;i<=k;i++)z+=C(k,i)*([1,1,-1,-1][i%4]);return z;};
const D=(n,r)=>{let a=Math.floor(n/r),b=n%r;return (r-b)*a*(a-1)/2+b*a*(a+1)/2;};
function model(r) {
 const q=2**r, max=r+(r%2), bad=2*r+1+(r%2), base=4;
 const cap=Object.fromEntries(Array.from({length:max-base},(_,i)=>{const j=i+base+1;return [j,Math.floor(Math.min(2**(r-(j-1-(j%2===0?1:0))-1),2*j-1>2*r?0:2**(2*r-2*j-1)-2**(r-2*j-1)*S(2*j-1)))];}));
 const T=Array.from({length:max+1},()=>[]);for(let n=0;n<=q/2;n++){
  T[base][n]=D(n,base);
  for(let w=base+1;w<=max;w++){
   if(n<w){T[w][n]=T[w-1][n];continue}
   const k=n-w;
   let X=k;for(let a=base+1;a<=w;a++){let budget=C(w,a)*(cap[a]-w+a);let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}
   T[w][n]=Math.min(T[w-1][n],Math.max(D(n,w),X+T[w][k]));
  }
 }
 const K=Array.from({length:bad+1},()=>[]),jb=4;
const caps=Array.from({length:bad+1},(_,a)=>a>2*r||a<1?0:Math.floor(2**(2*r-a-2)-2**(r-a-1)*S(a-1)));const jc=a=>caps[a];
for(let n=0;n<=q/2;n++){K[jb][n]=D(n,jb);for(let w=jb+1;w<=bad;w++){let v=K[w-1][n];if(n<w){K[w][n]=v;continue;}let k=n-w,X=k;for(let a=jb+1;a<=w;a++){let budget=C(w,a)*(jc(a)-w+a);if(budget<0){X=Infinity;break;}let b=a-1;while(b<w-1&&k*C(b+1,a)<=budget)b++;X=Math.max(X,(w-b)*k-Math.floor((budget-k*C(b,a))/C(b,a-1)));}K[w][n]=Math.min(v,Math.max(D(n,w),X+K[w][k]));}}
return {f:m=>m*(q/2+1-m)+2*(T[max][q/2-m]+K[bad][m]),cap};
}


function floor(r,H){
 let q=2**r,f=model(r).f,best=Infinity;
 for(let m=Math.ceil(2*H/(q/2-1));m<=q/2;m++)
   best=Math.min(best,Math.max(4*H+m,f(m),q/2+2+Math.ceil(8*(q/2-1)*H/q)-2*m));
 return best;
}

const expected=[4001,16196,65155,261358,1046889,4190456,16767578];
let H=976;
for(let r=8;r<=14;r++){
 const q=2**r,M0=q*(q/8-1)/2,z=floor(r,H);
 if(z!==expected[r-8])throw Error([r,z]);
 const next=2*Math.ceil(z/2);
 if(r<14 && !(M0<next && next<=M0+3*q/8))throw Error("half branch");
 console.log({q,lower:Math.min(M0,next),upper:M0,noOptimalHalf:next});
 H=next;
}
```
