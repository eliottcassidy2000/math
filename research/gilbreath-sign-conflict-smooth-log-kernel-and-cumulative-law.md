# The signed wheel conflict has a local logarithmic kernel

[Euler's all-orders dyadic formula](https://github.com/eliottcassidy2000/math/blob/cc243149b4f860c4bf6f3e975ddf3be667ea7e70/research/euler-gilbreath-alternating-sign-all-log-orders.md) pairs two harmonic prime profiles. For any smooth compactly supported test f on the positive axis there is a single **local kernel** for all such averages. As before δ_m is the conditional conflict probability in the wheel model, not a prime-gap statistic.

Let C=γ−1−log 2 and define

    K(z) = 1 + C/z − ∫₀^(log 2) w/[z(z+w)(exp(w)−1)] dw.

For every fixed J>0,

    Σ_m f(m/X) δ_m
       = (1/3) ∫₀^∞ f(u) K(log(Xu)) du/u + o_f((log X)^(-J)).

Thus the profile for arbitrary smooth tapers is logarithmically uniform to leading order, and the coefficients at higher orders are moments of one truncated kernel. In particular its first terms in z are 1+C/z−Li₂(1/2)/z². There is also a finite real constant C₀ such that

    Σ_(3≤m≤Y) δ_m = (log Y)/3 + (C/3) log log Y + C₀ + o(1).

## Pair before choosing the taper

As in the dyadic proof, the product remainder and the prime denominator correction cost only O_f(polylog(X)/X). Swap prime and length to obtain (1/3)Σ_p H_p(f)/p with

    H_p(f)=Σ_(2≤h≤floor((p+1)/2)) f((p−h)/X)/h.

Writing t=p/X and separating f(t), uniformly on the contributing compact t interval we have

    H_p(f)=f(t)(log X+log t+C) + G_f(t) + O_f(1/X),
    G_f(t)=∫₀^(1/2) [f(t(1−v))−f(t)] dv/v.

Indeed the bracket divided by v is regular at zero, and its Riemann-sum error is O_f(1/X); the remaining constant term is the ordinary harmonic sum. Both profiles are smooth with fixed compact support up to the factor log X. The [classical prime number theorem with error](https://www.persee.fr/doc/marb_0770-8459_1899_num_59_1_2449), followed by partial summation, replaces the prime sum by the integral with density dt/(log X+log t), to every fixed log order.

In the G_f term change variables from t to u=t(1−v) in the first summand, leaving u=t in the second. The measure is unchanged, du/u. Let w=−log(1−v); then dv/v=dw/(exp(w)−1). The difference of the two density denominators is −w/[z(z+w)] at z=log(Xu). This gives the displayed kernel. The apparent endpoint logs have become an ordinary compact integral; its moments can be expanded uniformly, and ∫₀^(log 2) w dw/(exp(w)−1)=Li₂(1/2).

For the cumulative law, the dyadic increments at X=2^j are (log 2)/3+C/(3j)+O(j^(-2)) by Euler's expansion, so after summing one obtains the constant along dyadic Y. The smooth-test leading limit extends by positivity to interval indicators on [1,2], whose limiting logarithmic measure has no atoms. Their distribution functions converge uniformly there (partition into a finite mesh and use monotonicity). The partial last dyadic block therefore contributes (1/3)log(Y/2^j)+o(1), uniformly in Y∈[2^j,2^(j+1)]. The log-log term changes by o(1) within that last block, completing the statement.

The same idea appears here as a scale change in the dyadic staircase, a named signed CRT product retained before averaging, and a logarithmic harmonic correction of the Euler product. This is an averaged kernel, not a pointwise expansion of δ_m or a distribution for consecutive-prime windows.

## Numerical illustration

For f(u)=(u−1)^2(2−u)^2 on [1,2] and zero elsewhere (its first derivative is Lipschitz, enough here), X=8192 gives 0.00654663 for the exact wheel sum, 0.00658664 from the kernel, and 0.00752957 from the leading term.

```js
console.log((()=>{const R=[128,512,2048,8192],U=4*R.at(-1)+3,C=new Uint8Array(U+1),P=[];for(let p=2;p<=U;p++)if(!C[p]){P.push(p);for(let j=p*p;j<=U;j+=p)C[j]=1}
const g=.5772156649015329,L=Math.log(2),c=g-1-L;
const kernel=z=>{let t=0,a=512;for(let j=0;j<a;j++){let w=L*(j+.5)/a;t+=w/(Math.expm1(w)*z*(z+w));}return 1+c/z-t*L/a;};const f=u=>(u-1)**2*(2-u)**2;
return R.map(X=>{let num=0,lead=0,predicted=0;for(let m=X;m<2*X;m++){let p1=0,p2=0;for(const p of P){if(p<m+2)continue;if(p>2*m+1)break;let z=1/(2*(p-m)*(p-1)+1);p1+=Math.log1p(-z);p2+=Math.log1p(-2*z);}let q=Math.expm1(p2)/3-4*Math.expm1(p1)/3;num+=f(m/X)*q;}
const a=1024;for(let j=0;j<a;j++){let u=1+(j+.5)/a;lead+=f(u)/(3*u*a);predicted+=f(u)*kernel(Math.log(X*u))/(3*u*a);}return [X,num,predicted,lead];});})());
```
