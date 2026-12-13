# Exact additive-seam minima through 1,048,576 rows

**Subsequent result.** Hardy's [occupied-edge induction](https://github.com/eliottcassidy2000/math/blob/6966bb0372208cef3291c9da204542fc7a703689/research/hardy_additive_seam_all_ranks_after_gap_seed_20261213.md) uses the exact rank-15 second cost to prove the minimum at every rank and the attained next cost at every rank from 15 onward. The table below records the bounds this separate finite replay certifies, not the current limit of the theorem.

At size q=2^r the binary additive seam chooses an arbitrary covector z[x] at each address x. An unordered pair xy is bad when dot(z[x]+z[y],x+y)=0. For each of the following ranks the exact unrestricted minimum is q(q/8−1)/2. All minimizing masks have eight parallel affine (r−3)-flats, with bad edges only on pairs within the same flat.

| Rows | Exact minimum | Strictly larger cost is at least |
|--:|--:|--:|
| 65,536 | 268,402,688 | 268,427,264 (attained) |
| 131,072 | 1,073,676,288 | 1,073,725,440 (attained) |
| 262,144 | 4,294,836,224 | 4,294,934,528 (attained) |
| 524,288 | 17,179,607,040 | 17,179,770,880 |
| 1,048,576 | 68,718,952,448 | 68,719,149,056 |

The smaller ranks through 131,072 use the [signed-rectangle gap cascade](https://github.com/eliottcassidy2000/math/blob/16a8b2f0a435f19ebfb0b456dcbb91914f218460/research/erdos_additive_seam_signed_rectangle_gap_cascade_20261213.md) as a starting point. There is also an [independent closure through rank 18](https://github.com/eliottcassidy2000/math/blob/39c4ce3ccd25e4b779021f965a92ce855e90bc1d/research/additive_seam_16384_32768_bootstrapped_signed_rectangle_certificate.md). The extension to ranks 19 and 20 uses the *attained next cost* at rank 18, which is stronger than what is needed to prove the rank-18 optimum.

Starting with the proven strict-cost floor H=67,104,768 at rank 15, run [Shannon's signed half recurrence](https://github.com/eliottcassidy2000/math/blob/3302158a54a2620486183bda81fb96e3a3d85236/research/shannon_additive_seam_exact_8192_signed_polar_clique_counts_20261213.md) at ranks 16, 17, and 18. It gives no-optimal-half floors before parity rounding of 268,441,820, 1,073,754,380, and 4,294,992,127. Each exceeds not just the construction but its matched-half next cost M₀+3q/8. The latter is attained by one covector edit of the pullback; the [matched-half gap argument](https://github.com/eliottcassidy2000/math/blob/main/research/additive_seam_optimal_half_sharp_next_gap_64_128_20261213.md) applies at these sizes unchanged, since the fibers have power-of-two size at least four. Thus the second costs at these three ranks are exact, and the minimum and rigidity are forced by the optimal-half join.

At ranks 19 and 20 the elementary all-hyperplane average M≥4H(q−1)/(q−2) suffices to force an optimal half at every minimum. It gives the last two strict-cost floors (with rounding up to even by affine-plane parity); attainment is not asserted there. The same averaging alone does not settle rank 21. This is a finite certificate, not a proof of the proposed formula in all ranks.

## Replay

The same clique recursion is computed row by row. A common-neighbor slack below zero makes that selected clique impossible. For the other constraints, k≤slack cannot improve the baseline cross-deficit of k; when k>slack, binary search finds the largest degree index allowed by the binomial moment. The integer budgets and binding products are checked for safe exact representation. At these ranks the final quotient is less than k≤131,072 and its divisor is at most binom(36,18), so a noninteger stays farther from the neighboring integer than a binary64 rounding unit.

```js

function fast(r,H) {
 const q=2**r, h=q/2, max=r+(r&1), bad=2*r+1+(r&1), C=[];
 for(let w=0;w<=bad;w++){let a=Array(w+1).fill(1);for(let i=1;i<w;i++)a[i]=C[w-1][i-1]+C[w-1][i];C.push(a)}
 const sign=k=>C[k].reduce((s,c,i)=>s+c*[1,1,-1,-1][i%4],0);
 const d=(n,w)=>{const a=Math.floor(n/w),b=n%w;return (w-b)*a*(a-1)/2+b*a*(a+1)/2;};
 function table(wmax,cap){
  let t=Float64Array.from({length:h+1},(_,n)=>d(n,4));
  for(let w=5;w<=wmax;w++){
   const rules=[];let impossible=false;
   for(let a=5;a<=w;a++){const c=cap(a)-w+a;if(c<0){impossible=true;break}const Q=C[w][a]*c;if(!Number.isSafeInteger(Q))throw Error(["precision",r,w,a,Q]);rules.push([a,c,Q]);}
   if(impossible)continue;
   const next=t.slice();
   for(let n=w;n<=h;n++){
    const k=n-w;let X=k;
    for(const [a,c,Q] of rules)if(k>c){
      let high=w-1,low=a-1;
      while(low<high){const mid=(high+low+1)>>1;if(k*C[mid][a]<=Q)low=mid;else high=mid-1;}
      // C[a-1][a] is interpreted as zero.
      const p=C[low][a]??0;
      if(!Number.isSafeInteger(k*p))throw Error(["product",r,k,p]);
      X=Math.max(X,(w-low)*k-Math.floor((Q-k*p)/C[low][a-1]));
    }
    next[n]=Math.min(t[n],Math.max(d(n,w),X+next[k]));
   }
   t=next;
  }
  return t;
 }
 const T=table(max,a=>Math.floor(Math.min(2**(r-(a-1-(a%2===0?1:0))-1),2*a-1>2*r?0:2**(2*r-2*a-1)-2**(r-2*a-1)*sign(2*a-1))));
 const K=table(bad,a=>a>2*r?0:Math.floor(2**(2*r-a-2)-2**(r-a-1)*sign(a-1)));
 let ans=Infinity;
 for(let m=Math.ceil(2*H/(h-1));m<=h;m++)ans=Math.min(ans,Math.max(4*H+m,m*(h+1-m)+2*(T[h-m]+K[m]),h+2+Math.ceil(8*(h-1)*H/q)-2*m));
 return ans;
}
const expected=[268441820,1073754380,4294992127];
let H=67104768;
const minimum=q=>q*(q/8-1)/2;
for(let r=16;r<=20;r++){
 const q=2**r,M=minimum(q);
 const L=r<=18?fast(r,H):4*H+Math.ceil(4*H/(q-2));
 if(r<=18&&L!==expected[r-16])throw Error([r,L]);
 const R=2*Math.ceil(L/2);
 if(R<=M)throw Error(["unforced",r]);
 H=Math.min(R,M+3*q/8);
 console.log({r,q,M,noOptimalHalf:R,strictCostFloor:H});
}
if(H!==68719149056)throw Error("final floor");
```
