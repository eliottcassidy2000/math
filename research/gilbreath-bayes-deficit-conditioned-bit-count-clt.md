# Prefix bits carrying the Bayes deficit have a Gaussian count

The [conditioned address law](https://github.com/eliottcassidy2000/math/blob/e17a179b72b9e67a374ac767a835428c9f97148c/research/gilbreath-bayes-deficit-conditioned-address-law.md) separates the initial, bulk and terminal states of the rare prefixes that carry the remaining Bayes advantage. Their total **number of one-bits** over m observed bits also has an exact limiting scale. Under the deficit-weighted prefix law,
```
 (K_m − μ m)/sqrt(m)  ⇒  Normal(0,σ²),
 0.29409 < μ < 0.29411,    σ²>0.
```
This is much lower than the unconditional Bernoulli one frequency 2/3. It concerns the synthetic cap-three experiment, not actual prime gaps.

## Two-state operations, one analytic pressure

Give each doubling transition weight exp(z) and each subtract-one transition weight one. This defines the analytic family T_z on the same weighted space as the [unweighted Bayes-rate proof](./gilbreath-switching-law-bayes-deficit-exact-exponential-rate.md). Its isolated simple largest mode continues to an analytic λ(z) for z near zero. The rest of the spectrum is uniformly separated there, so the moment generating function under deficit weighting is
```
 E exp(z K_m) = [C(z)/C(0)] · [λ(z)/λ(0)]^m + exponentially small relative error,
```
uniformly for complex z sufficiently close to zero, with C(0)>0. Consequently μ and σ² are the first two derivatives at zero of f(z)=log λ(z), and Taylor expansion at z=it/√m proves the asserted limit.

To see why these derivatives are nondegenerate, let L and K count length and doubling steps in a first-return loop to state 1. Assign each loop probability λ(0)^(−L). The Doob chain's factors telescope over a return, and its positive stationary law ensures eventual return. This probability has exponential tails: the operator killed on entering 1 has strictly smaller spectral radius. Otherwise its positive eigenvector (the essential radius is still at most 4/3) could be extended by zero at 1 to a nonnegative vector f with Tf≥λ f and a strict inequality at 1, contradicting the strictly positive left Perron vector. The killed graph on states ≥2 remains irreducible, ensuring f(2)>0 in this argument.

First-return decomposition now yields Σ exp(zK−f(z)L)=1 near zero. Differentiate this analytic identity twice:
```
 μ = E[K]/E[L],
 σ² = E[(K−μL)²]/E[L].
```
The loops 1→2→1 and 1→2→4→3→2→1 have (K,L)=(1,2) and (2,5), with positive probabilities. Their unequal ratios force σ²>0. This identifies the mechanism behind the Gaussian fluctuations rather than assuming independent conditioned bits.

## Certified bias bracket

Use convexity of f (as the limit of normalized log moment generating functions) and compare its secants at doubling weights 9999/10000, 1, and 10001/10000. The same rational sub- and supersolution test as for the unweighted operator works, extending the positive vector beyond N by ratio 7/10. The final comparisons bound log(1+z) between z−z²/2 and z−z²/2+z³/3 using only integers.
```js
function probe(u,v) {
 const N=176,S=10n**110n,D=10n**24n;let x=Array(N+1).fill(S);x[0]=0n;
 const T=(a)=>v*x[a-1]+(2*a<=N?u*x[2*a]:0n);
 for(let i=0;i<4000;i++){let y=x.map((_,a)=>a?T(a):0n),b=y[1];x=y.map(z=>z*S/b);}
 let lo=2n*D,hi=0n;
 for(let a=1;a<=N;a++){
   let d=v*x[a],S=T(a);let l=D*S/d;if(l<lo)lo=l;
   let p=Math.max(0,2*a-N),K=10n**BigInt(p),z=D*(S*K+(p?u*x[N]*7n**BigInt(p):0n)),w=d*K,r=(z+w-1n)/w;if(r>hi)hi=r;
 }
 let Z=10n**BigInt(N+1),Y=7n**BigInt(N+1),nr=D*(10n*v*Z+7n*u*Y),dr=7n*v*Z;
 if((nr+dr-1n)/dr>hi)hi=(nr+dr-1n)/dr;
 return [lo,hi,D];
}
const back=probe(9999n,10000n),mid=probe(1n,1n),forw=probe(10001n,10000n);
function logBr(a,b){ // a>b, and a/b is close to 1
 const z=a-b, Q=6n*b**3n,L=6n*z*b*b-3n*z*z*b;
 return [L,L+2n*z**3n,Q];
}
const L=logBr(mid[0],back[1]),LD=logBr(10000n,9999n);
const U=logBr(forw[1],mid[0]),UD=logBr(10001n,10000n);
if(100000n*L[0]*LD[2] <= 29409n*LD[1]*L[2])throw Error('lower');
if(100000n*U[1]*UD[2] >= 29411n*UD[0]*U[2])throw Error('upper');
```
The bound is a finite certificate for μ, not a floating-point estimate of the Gaussian limit. All quantities describe prefixes under the Bayes-deficit tilt, not the input's unconditional or merely surviving-prefix law.
