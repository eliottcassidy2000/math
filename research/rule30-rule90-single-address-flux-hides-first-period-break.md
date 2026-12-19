# Rule 30: the Rule 90 flux hides the first right-wing clock break

Use the public single-cell initial condition. The [Rule 90 two-slab split](https://github.com/eliottcassidy2000/math/blob/09078cbeb85767ee2fd0f1e474b564d8ec1ad25f/research/euler-rule30-sparse-two-slab-rule90.md) makes the [two-address Rule 150 boundary trace](https://github.com/eliottcassidy2000/math/blob/e938a378702dd2dd7b3d307be7fbb705df8344d5/research/rule30-moving-wing-boundary-exact-corner-flux.md) collapse to **one address and a binary finite difference** for a constant-width mask. The first right-wing period break is invisible to this difference, even if the cut is displaced and the two slabs are separated by an odd number of doublings. The next address gives an exact test in the preceding clock.

## The selected boundary address

Let M be dyadic, 0<=d<=M/4, |I|<=d, and epsilon=+1 or -1. Write c=d+epsilon I and g(r,j)=u_(M-d+r)(epsilon(M-d+r-j)). Keep sources at distances 0 through w, with w+1<M/2. Let j be the unique integer in {w,w+1} with j+c even, and put n=(j+c)/2. For Delta f(r)=f(r+1)+f(r), the masked Rule 90 forcing response at site I, time 2M-d, is
```
    E_w(M) = [c=0] + Delta^n g(0,j).
```
Here Delta acts only in r; the source is v_s(i)=u_s(i)(1+u_s(i+1)). All calculations are binary.

Indeed the source identity at distance a is g(r+1,a+1)+g(r,a-1)+g(r,a+1). Its adjoint weight is K_(r,a)=[z^(a+c-1-2r)](1+z²)^(M-1-r). Telescope as in the moving-wing flux proof, with this two-parent kernel. There are two missing spatial terms, K_(r,w+1)g(r,w) and K_(r,w+2)g(r,w+1); the exponents differ by one, so exactly one address can have nonzero weight at any offset, and the selected address does not change with r. Extend the source mask downward through all negative a, which have zero source; this keeps the cancellation at the outer rim exact. The initial weight is 1 only at c=0 and address zero by Frobenius, and the final endpoint is outside the stencil. At the selected address the remaining coefficient is [z^(2n-2r)](1+z²)^(-1-r), or binomial(n,r) for 0<=r<=n. Thus the flux is the named finite difference. In particular those consecutive widths that select the same address have identical responses.

## The invisible break and the next boundary

Give the two compared slabs scales N and 2^t N with t>=1, and use the same shift d, read site I, and mask on the right. Let D be the first right address whose prefix period exceeds N, and assume the addressed width lies in the above range at N. The triangular right-edge update gives a pure prefix cycle and permits at most one doubling per added address. So at address D the time traces differ by the constant 1 between the two slabs, since their start times differ by an odd multiple of N. At all smaller addresses they agree. If the selected address is D, the difference order n is positive and kills this constant. The right strip therefore agrees whenever the selected address is at most D. Unlike the Rule 150 first-period-break test, this blind spot does not depend on D being even.

If the selected address is D+1, write B(r)=u_(N-d+r)(N-d+r-(D-1)). The exact difference of the two strip responses is
```
    E_w(N)+E_w(2^t N) = Delta^(n-1)(1+B)(0).
```
The right recurrence b_i(s+1)=b_i(s)+(b_(i-1)(s) OR b_(i-2)(s)) proves the formula: in comparing the slabs at i=D+1, b_D is complemented and b_(D-1) is unchanged, so the derivative of the difference is 1+B. No assumption about the period at D+1 is necessary. When n>=2 the 1 drops out too. This is a finite-difference test on a named wing clock, not a nonzero statement for the center or its interior source parity.

## Direct replay

Masked full Rule 90 propagation checks 960 strip reads. The 48 first-break comparisons are all blind; 28 of 48 next-boundary comparisons differ (some parameter choices coincide).
```js
const O=1600n,R=[1n<<O];
for(let t=0;t<1024;t++){const x=R[t];R.push((x<<1n)^(x|(x>>1n)));}
const bit=(t,i)=>Number((R[t]>>(O+BigInt(i)))&1n);
function flux(M,d,I,e,W){
 let x=0n;for(let r=0;r<M;r++){
   let s=M-d+r,S=0n;
   for(let j=0;j<=W;j++){const i=e*(s-j);if(bit(s,i)*(1-bit(s,i+1)))S|=1n<<(O+BigInt(i));}
   x=(x<<1n)^(x>>1n)^S;
 }
 return Number((x>>(O+BigInt(I)))&1n);
}
function diff(n,f){let z=0;for(let r=0;r<=n;r++)if((r&n)===r)z^=f(r);return z;}
let checks=0,blind=0,next=0,nextNonzero=0;
for(let N of [32,64,128,256]){
 let W=0;while(bit(N,N-W)===bit(0,-W))W++;
 for(let d of [0,1,N/8,N/4])for(let I of [-d,0,d])for(let e of [-1,1])for(let w of [0,3,W-1,W,W+1]){
   const c=d+e*I,b=(M,r,j)=>bit(M-d+r,e*(M-d+r-j));
   const E=flux(N,d,I,e,w),F=flux(2*N,d,I,e,w),j=w+((w+c)&1),n=(j+c)/2;
   for(const [M,val] of [[N,E],[2*N,F]]){
      if(val!==(Number(c===0)^(diff(n,r=>b(M,r,j)))))throw [N,d,I,e,w];
      checks++;
   }
   if(e===1&&j===W){if(E!==F)throw "first break";blind++;}
   if(e===1&&j===W+1){
     const J=diff(n-1,r=>1^b(N,r,W-1));
     if(J!==(E^F))throw "next break";next++;nextNonzero+=J;
   }
 }
}
console.log({checks,blind,next,nextNonzero});
```
