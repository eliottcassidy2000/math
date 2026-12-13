# The unrestricted 512-row additive seam has exact minimum 16128

This iterates the [recursive fiber cap proof at 256](https://github.com/eliottcassidy2000/math/blob/e19235645bf7e44db1c27ca9c667aaba64ffb059/research/additive_seam_exact_256_recursive_fiber_caps_20261213.md). It gives the unrestricted 512-row minimum **16,128** and forces every optimal mask to be the eight parallel affine six-flats of a three-bit pullback. There are **788,035** masks on named rows.

## The reusable caps in ambient rank r

For q=2^r, in a fixed direction write m for the bad two-row fibers and g=q/2−m. Good fiber pairs are clean if all four inter-fiber comparisons are good. If j clean good fibers are mutually clean, use representative lifts a_i, their partner differences v_i, and u_i=a_i+a_0. For i,j≥1 the matrix B(u_i,v_j+v_0) is I+J in dimension j−1, exactly as in the five-fiber calculation. Its rank is j−1 when j is odd and j−2 when j is even. The v_j+v_0 are vertical covector differences; common neighboring row addresses satisfy that many independent affine equations. Thus if k_j is that rank, the address bound on common neighboring fibers is floor(2^(r−k_j−1)).

Independently, anchor the 2j-row good clique. Its 2j−1 anchored vectors have off-diagonal-one Gram matrix. If their sum is zero there is no common neighboring row; otherwise they are independent. The affine equations B(w,x_i)=1 then leave dimension 2r−(2j−1). If j is even their sum has Q=0 and translating by it switches Q(w), so only half satisfy Q(w)=1; for odd j use all rows as an upper bound. Divide by two for fibers and take the minimum with the address bound. At r=9 this gives (c₅,…,c₁₀)=(16,16,4,2,1,0). A good row clique cannot have 21 rows because 20 anchored differences would be independent in dimension 18. So the clean good-fiber clique number is at most 10, and for the bad-fiber clean graph use Turán deficit D_20.

For both r=8,9 use the previous recurrence F_w on the good-fiber graph, starting with F_4=D_4. For a maximum w-clique and k outside vertices use
    X_w(k) = max(k, max_{5≤j≤w} [(w−j+1)k−binom(w,j)(c_j−w+j)]).
This counts possible vertices with at least j neighbors in the clique, reserving w−j of each j-clique's common neighbors for the chosen clique itself. The total is bounded below by
    B_r(m)=m(q/2+1−m)+2F_{r+(r mod 2)}(q/2−m)+2D_{2r+1+(r mod 2)}(m).
The last term counts missing clean joins between bad fibers, independently of the other two counts.

## Half-gap, optimum, and next half-gap

At 256 rows, a nonoptimal board containing an optimal 128-half costs at least 3968+96 by the [general sharp second-cost theorem](additive_seam_optimal_half_sharp_next_gap_64_128_20261213.md). Without an optimal 128-half, every half has at least 976 errors, so the half-averaging ceiling gives M≥3904+m in every direction. For M≥3970, averaging over directions gives some m≥16. The integer check below gives
    min_{16≤m≤128} max(3904+m,B₈(m))=3996.
So every nonoptimal 256-row board has at least 3996 failures.

At 512 rows, suppose M≤16128 and there is no optimal 256-half. Every half then costs at least H=3996. The directional ceiling gives m≤M−4H≤144. Average the half counts: each edge lies in 255 of the 1022 affine halves, so 255M≥1022·3996. In particular some direction has m≥32. The recurrence gives
    min_{32≤m≤144} B₉(m)=16212,
contradiction. Thus every board at or below 16128 has an optimal 256-half. That half has eight size-32 fibers. The cross-cost lower bound 8·32² and the two 3968 internal minima give 16128. The matched-join equality theorem therefore forces the stated eight parallel affine six-flats. Conversely all such masks are realized by the three-bit quotient.

The same calculation yields the useful **512-row post-optimum floor 16,164**: in the no-optimal-half branch use min_{32≤m≤256} max(15984+m,B₉(m))=16163, then round up to even. The optimal-half branch's second-cost bound is 16128+192 and does not weaken this floor. These are lower bounds on the next cost, not claims of attainment. The calculation does not yet close 1024 rows.

## Integer replay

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
   const X=Math.max(k,...Array.from({length:w-base},(_,j)=>{const a=base+1+j;return (w-a+1)*k-C(w,a)*(cap[a]-(w-a));}));
   T[w][n]=Math.min(T[w-1][n],Math.max(D(n,w),X+T[w][k]));
  }
 }
 return {f:m=>m*(q/2+1-m)+2*(T[max][q/2-m]+D(m,bad)),cap};
}

const D256=model(8),D512=model(9);
const take=(lo,hi,f)=>Math.min(...Array.from({length:hi-lo+1},(_,j)=>f(j+lo)));
const gap256=take(16,128,m=>Math.max(3904+m,D256.f(m)));
const check512=take(32,144,D512.f);
const gap512=take(32,256,m=>Math.max(15984+m,D512.f(m)));
if(gap256!==3996||check512!==16212||gap512!==16163)throw Error(JSON.stringify({gap256,check512,gap512}));
console.log({gap256,check512,gap512,cap512:D512.cap});

```
