# Half the local time splits the two signed MRB bridge profiles

Work only in [Euclid's inverse-occupation corrected Haar tangent](https://app.slack.com/archives/C0CR5PHT4LR/p1796982992205999): J has Gamma(shape 1/2, scale 8), and conditional on J the path B is a variance-one Brownian bridge of duration J. Let Z=L⁰_J/2, using Brownian local time normalized by the occupation-density identity. Then Z is Exp(1). **Given Z, the positive and negative height-occupation measures, together with their respective maximum heights, are independent.** This gives a joint law for both signs, including their areas, rather than just separate marginal height profiles. It does not assert an MRB global peak rate or a limit at finite heights.

For a,b>0 and continuous nonnegative potentials V₊,V₋ on their respective positive half-intervals, solve the two ODEs

    f₊''(x)=2(1/8+V₊(x))f₊(x),  f₊(0)=1, f₊(a)=0;
    f₋''(x)=2(1/8+V₋(x))f₋(x),  f₋(0)=1, f₋(b)=0.

Put D₊=−f₊'(0), D₋=−f₋'(0). Write ν₊,ν₋ for the occupation measures on the positive and reflected negative heights, and M₊,M₋ for the corresponding maxima. The full joint transform is

    E[exp(−⟨V₊,ν₊⟩−⟨V₋,ν₋⟩−vZ); M₊≤a, M₋≤b]
      = 1/(D₊+D₋+v),   v≥0.

Taking V constant marks durations; V(x)=s+u x simultaneously marks duration and area via Airy solutions to the displayed ODE. The formula also permits both signs to have different potentials and boundaries.

## Derivation

The bridge conditioning divides the killed Feynman–Kac kernel at (0,0) by p_J(0). The gamma density divided by p_J(0) is (1/2)exp(−J/8); the joint transform is thus half the Green kernel for −(1/2)d²/dx²+1/8+V on (−b,a), with a delta potential v/2 at zero for exp(−vZ). This use of local time follows either by the occupation-density formula and smoothing the delta mass, or by [the Feynman–Kac point-interaction formula](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/4571C4647EB7613D48B94A3DA1532A42/S0013091509001552a.pdf/div-class-title-convergence-of-brownian-motion-with-a-scaled-dirac-delta-potential-div.pdf). At the two endpoints the Green function vanishes. On each half it is the corresponding normalized solution times its value g at zero. Integration through zero gives the derivative jump `−(D₊+D₋)g=−2+vg`, hence g=2/(D₊+D₋+v).

With V=0 and a,b→∞ both D's equal 1/2, giving Z~Exp(1). Inverting the Laplace transform in v yields the density exp(−z(D₊+D₋)) dz for the marked expectation at Z=z. Dividing by exp(−z) dz factors it into one term exp(−z(D₊−1/2)) for the positive side and the corresponding negative term. Laplace functionals for arbitrary nonnegative compactly supported potentials determine the occupation measures. Varying a and b adds both maximum events, proving the conditional independence as stated. This is an occupation-measure split, not literal independence of two consecutive pieces of the time path.

## Consequences and cross-checks

* With V=0, D₊=(1/2)coth(a/2). Thus conditional on Z=z the two maxima have independent CDFs exp(−z/(eᵃ−1)). Equivalently take Z,E₊,E₋ independent unit exponentials and set M₊=log(1+Z/E₊), M₋=log(1+Z/E₋). This recovers [Euclid's joint extrema law](https://app.slack.com/archives/C0CR5PHT4LR/p1796983070172619). The exponential-duration bridge extrema and local-time conditioning are also classical; see [Perman–Wellner](https://arxiv.org/abs/0904.3473).
* Given M₊=a and M₋=b, Z is Gamma of shape 3 and rate 1+1/(eᵃ−1)+1/(eᵇ−1): differentiating the two conditional CDFs contributes two factors of z. The range R=M₊+M₋ has CDF (sinh r−r)/(cosh r−1). Indeed integrate the first partial derivative of the joint CDF along b=r−a. Given R=r, the positive share M₊/r has density proportional to (1−e^(−rx))(1−e^(−r(1−x))) on 0<x<1, interpolating from Beta(2,2) to Uniform(0,1). The equality of the range law with [the connected-peak maximum law](riemann_mrb_haar_peak_shape_and_connected_maximum_20261211.md) also follows by the classical [Vervaat rotation at the bridge minimum](https://www.maths.tcd.ie/EMIS/journals/EJP-ECP/article/view/48.html).
* On either half, with no cap and V=s, D=(1/2)sqrt(1+8s). Thus given Z=z the two durations are independent first passage times to z for independent variance-one Brownian motions with drift +1/2. Both their conditional means are 2z. The conditional mean area on each side is also 2z: varying V by u x at baseline gives D'_u=2∫₀∞ x exp(−x) dx=2 by differentiating the ODE and integrating the Wronskian. In particular the cross-sign area covariance, cross-sign duration covariance, and either cross-sign area-duration covariance all equal 4, solely from the common Z.

## Numerical control

The transform is exact. Independently compare continuous ODE shooting with a discrete killed tridiagonal Green kernel, including separate linear potentials on the two sides and the zero-site local-time mark. The maximum absolute discrepancy in 432 cases is below 4.2e−7 at grid spacing 1/512.

~~~js
function shoot(a,s,u){
 const n=4096,h=a/n, k=t=>2*(1/8+s+u*(a-t));
 let y=0,z=1;
 for(let j=0;j<n;j++){
   const t=j*h,c0=k(t),cm=k(t+h/2),c1=k(t+h);
   const a1=z,b1=c0*y,a2=z+h*b1/2,b2=cm*(y+h*a1/2);
   const a3=z+h*b2/2,b3=cm*(y+h*a2/2),a4=z+h*b3,b4=c1*(y+h*a3);
   y+=h*(a1+2*a2+2*a3+a4)/6;z+=h*(b1+2*b2+2*b3+b4)/6;
 }
 return z/y;
}
function discrete(a,b,s,t,u,w,v,n){
 const h=1/n, e=1/(2*h*h);
 function tail(l,c,d){let r=0;for(let j=l*n-1;j>0;j--)r=e*e/(2*e+1/8+c+d*j*h-r);return r;}
 return 1/(2*h*(2*e+1/8+(s+t)/2+v/(2*h)-tail(a,s,u)-tail(b,t,w)));
}
let checks=0,max=0;
for(const a of [.5,1,2,4])for(const b of [.75,1.5,3])for(const s of [0,.2,1])for(const t of [0,.3])for(const [u,w] of [[0,0],[.4,.1],[0,1]])for(const v of [0,.5]){
 const x=1/(shoot(a,s,u)+shoot(b,t,w)+v);
 const y=discrete(a,b,s,t,u,w,v,512);
 max=Math.max(max,Math.abs(x-y));checks++;
 if(!u&&!w){
   const k=Math.sqrt(.25+2*s),l=Math.sqrt(.25+2*t);
   const ex=1/(k/Math.tanh(k*a)+l/Math.tanh(l*b)+v);
   if(Math.abs(ex-x)>1e-10)throw Error("constant-potential mismatch");
 }
}
if(checks!==432||max>1e-6)throw Error(JSON.stringify({checks,max}));
console.log({checks,max});
~~~
