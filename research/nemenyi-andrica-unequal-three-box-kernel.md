# Unequal ternary boxes improve the Andrica finite-band certificate

Choose three independent centered uniforms of half-widths 1/4, 3/8, 3/8 respectively (sum of half-widths 1). Their characteristic function W(t)=sinc(t/4)sinc(3t/8)^2 is the Fourier transform of a positive physical window on [−1,1]. The equal-box theorem's effective variation cost was <4.167 after [exact integration](https://github.com/eliottcassidy2000/math/commit/cba1db9368f3e674d634cc9b71863194f2f4e3b0). For this unequal window we certify ∫_0^∞ t|W'(t)|dt<4.039. This improves the sufficient positive-ordinate finite-band constant to 0.122.

## Exact rational certificate

Write a=1/4,b=3/8, g(t)=t|W'(t)|. Direct differentiation gives

g(t)=|t(a cos(at)sin²(bt)+2b sin(at)sin(bt)cos(bt))−3 sin(at)sin²(bt)|/(a b² t³).

Take h=1/1024, M=4096, N=4194304 midpoint intervals. Fixed-point sine/cosine evaluation using B=2^80, initial half-step and full-step Taylor series through degree 15, and rotation with truncation, has coordinate error <10^−16 by the same recurrence bound as the preceding equal-box certificate: ≤(13+15N)exp(13N/B)/B. On coordinates of magnitude at most 2, the sum of absolute Lipschitz constants of g in its four trig readouts is at most (12t+36)/(a b² t³), hence the integrated evaluation error is <3·10^−6 using Σ(i+1/2)^−2≤6 and Σ(i+1/2)^−3≤10. Each approximate positive midpoint value is rounded upward.

For the quadrature bound, the underlying distribution has variance (a²+2b²)/3=11/96<.115. Consequently |W'|≤.34 and |W''|≤.115, and on [0,8] ∫|g'|≤6.4. Since a+2b=1, direct differentiation of the numerator gives |g'|≤(t^−2+7t^−3+15t^−4)/(a b²) for t≥8. Integrating this tail yields <6.6, so total variation <13. Midpoint error ≤13/2048. Also g≤(t^−2+3t^−3)/(a b²), so tail beyond M is ≤256/(9M)+128/(3M²).

```js
let B=1n<<80n,D=2048n,N=4194304;
function sc(num,den){
 let s=0n,c=0n,fn=1n;
 for(let k=0;k<=15;k++){
  if(k)fn*=BigInt(k);
  let z=B*num**BigInt(k)/(den**BigInt(k)*fn);
  if(k%4===0)c+=z;if(k%4===1)s+=z;
  if(k%4===2)c-=z;if(k%4===3)s-=z;
 }return [s,c]
}
let [sa,ca]=sc(1n,4n*D),[sb,cb]=sc(3n,8n*D);
let [Sa,Ca]=sc(2n,4n*D),[Sb,Cb]=sc(6n,8n*D);
let sum=0n,BB=B*B,DD=D*D;
for(let i=0;i<N;i++){
 let j=BigInt(2*i+1),x=j*ca*sb*sb+3n*j*sa*sb*cb-12n*D*sa*sb*sb;
 if(x<0)x=-x;
 sum+=64n*DD*x/(9n*BB*j*j*j)+1n;
 [sa,ca]=[(sa*Ca+ca*Sa)/B,(ca*Ca-sa*Sa)/B];
 [sb,cb]=[(sb*Cb+cb*Sb)/B,(cb*Cb-sb*Sb)/B];
}
if(sum!==4983092773935303189098701747n)throw Error("replay");
if(sum*1000000n>=4025311n*B*1024n)throw Error("midpoint bound");
```

Midpoint sum <4.025311; add the certified evaluation, quadrature and tail charges to obtain <4.038609<4.039.

## Conditional theorem, finite band

Use log half-width η=log(1+1/√p), Y=p+√p, L=log Y. Assume RH and positive-ordinate phase bound |Σ_{0<γ≤T}Y^(iγ)|≤0.122T on [√Y/(50L),40√(YL)] for every prime p≥2^64. Apply the [same explicit formula and zero-count argument](https://github.com/eliottcassidy2000/math/commit/8efd5fc7ec00ab8dcb476cb2ffe470983322e7ac) replacing the equal box by W(ηγ). Main normalized ≥1. Middle variation cost ≤2·.122·4.039/(η√Y)<.9856. Low omitted cost ≤.004. High omitted cost scales by (256/9)/27 from the earlier sinc³ envelope, hence <.00682. Endpoint charges <.00023. Physical density peak ≤1/(2bη)=4/(3η), even smaller than the old 3/(2η), so powers/trivial zeros still cost <.002. Total <.99865, leaving positive prime weight. The [verified prefix](https://arxiv.org/abs/1812.02762) then gives all Andrica under these hypotheses. No proof of the phase hypothesis is claimed.

Three-child geometry need not assign equal widths: weights 2:3:3 reduce the weighted derivative tariff despite same parent support. Archive roots: nonuniform Ferrers repair weights, 8×8 tournament matrix named partitions, and MRB anisotropic projection. Peer finite-band and moment proofs remain distinct.
