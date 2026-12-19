# Rule 180: Pascal chains give every orbit period and the sharp seam delay

The [run-parity seam theorem](https://github.com/eliottcassidy2000/math/blob/428d02a8c93939f578e0d7619adbe1d4bdda14c8/research/eca-120-180-210-strict-wedge-all-width-classification.md) identifies which finite words stay transparent. The same invariant actually puts the entire moving-frame dynamics on independent Pascal chains. Unlike the [Rule 120 control](https://github.com/eliottcassidy2000/math/blob/7cada091a25e1649c985803ef3d250becef3de18/research/rule120-doubling-obstruction-and-sharp-seam-delay-through-width20.md), the longest Rule 180 rejection time is linear and exact at every width.

## Dynamics on each run-parity fiber

Index the finite word from the far-right endpoint toward the old origin, starting with index 0 and zero padding on lower indices. The moving update is x_i'=x_i XOR x_(i−1)(1−x_(i−2)). Let r_i be the invariant parity of the run of 1s starting at i and continuing toward lower indices, with r_i=0 at a zero. Then r_i=x_i(1−r_(i−1)). Its invariance follows inductively: whenever x_i toggles, x_(i−1)=1 and x_(i−2)=0, hence r_(i−1)=1, making r_i independent of that toggle.

At indices with r_i=1, x_i is fixed at 1. If r_i=r_(i−1)=0 then x_i is fixed at 0. Every remaining index i has r_(i−1)=1 and r_i=0 and represents one free bit, y_i=1 XOR x_i. On that index the toggle is 1 XOR x_(i−2). Since r_(i−1)=1 implies r_(i−2)=0, the upstream site i−2 is either another free site or a fixed zero. Thus the free sites split into stride-two chains. In each chain of length ℓ, label its values y_1,…,y_ℓ with sentinel y_0=1. The update is y_j'=y_j XOR y_(j−1).

The same Pascal coefficients govern the mod-two Gilbreath comparison, but here they act on staggered *run-parity fibers* and do not control any integer prime-gap fold. On the augmented chain, the t-step operator is (I+N)^t, where N shifts one place and drops the endpoint. At a power of two P, this is I+N^P. If P≤ℓ the sentinel forces an actual change at place P, regardless of every other bit. If P>ℓ it is the identity. Thus a word with longest chain length M has period exactly the smallest power of two strictly greater than M. The largest period on n free initial positions is the smallest power of two strictly greater than floor(n/2), attained by the parity word 1010… with a chain of that length.

For completeness, the generating function for the number of n-site states whose longest chain is at most M is
`(1+z) A_M(z)/(1−z A_M(z))`, where `A_M(z)=Σ_(j=0)^M (2z²)^j`. Indeed the independent-set marker word r has a unique parsing into monomers 0 and dimers 10, with an optional terminal 1. A dimer contributes one free bit and consecutive dimers form one whole chain. Subtracting cumulative counts yields every period population. Complementation gives the same argument for the Rule 210 fiber behind a fixed zero separator in complemented coordinates.

## First leak, with marked endpoints

Take x_0=x_w=1 and compare with the unextended word at the old endpoint x_w. If x_(w−1)=1 initially the first strict-wedge discrepancy is row 1. If x_(w−1)=0 and r_(w−2)=0, its bit stays zero and there is no leak. If x_(w−1)=0 and r_(w−2)=1, it is the last bit of a chain, with y_ℓ(0)=1. Let d be the distance backward in its chain to the nearest *earlier* 1 of the complemented register, including the sentinel. For t<d, the binomial expansion cannot reach that bit or any earlier nonzero bit; at t=d its coefficient equals 1. Thus x_(w−1) first flips at time d. The old endpoint is unchanged until then because its driver uses x_(w−1). The first strict-wedge discrepancy is exactly d+1, independently of the old guard.

For even w the chain can have length w/2, rooted at the free index 1 after r_0=1. For odd w its root must be even to reach index w−1, and index 2 cannot be a root since r_1=0. Thus its length is at most max(0,(w−3)/2). Both bounds are attained: take all ones up to w−2 with x_(w−1)=0 for even w; for odd w≥5 take x_0=1,x_1=x_2=0 and fill x_3 through x_(w−2) with ones, with x_(w−1)=0. All upstream free bits on the final chain have y=0, so the first toggle waits for the sentinel. For w=1,3 an initial adjacent pair at the seam attains row 1. The sharp latest failures are therefore **1+w/2 for even w, and max(1,(w−1)/2) for odd w**.

## Replay

Check 131,070 states through n=16 for the period statement, and independently all trimmed words through width 15 for the failure maxima.

```js
for(let n=1;n<=16;n++){
 const mask=(1<<n)-1,T=x=>x^((x<<1)&~(x<<2)&mask);
 let maxDelay=0;
 for(let u=0;u<=mask;u++){
  let r=0,M=0;const free=[];
  for(let i=0;i<n;i++){
   const s=(u>>i&1)&(1^r);
   free[i]=r===1&&s===0?1+(free[i-2]||0):0;
   M=Math.max(M,free[i]);r=s;
  }
  let p=1;while(p<=M)p*=2;
  let z=u,m=0,first=0;
  const seam=n>1?3<<(n-2):0;
  do{if(n>1&&!first&&(z&seam)===seam)first=m+1;z=T(z);m++;}while(z!==u);
  if(m!==p)throw Error([n,u,m,p]);
  const ends=1|(1<<(n-1));
  if((u&ends)===ends)maxDelay=Math.max(maxDelay,first);
 }
 const w=n-1;
 if(w&&maxDelay!==1+Math.max(0,w%2?(w-3)/2:w/2))throw Error([w,maxDelay]);
}
```

The invariant and its linearization do not extend to Rule 30 by replacing this gate with OR. These are separate control and readout results, not a stationary-center or Gilbreath proof.
