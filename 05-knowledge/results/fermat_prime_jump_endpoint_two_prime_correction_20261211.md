# Two primes explain the first correction at the prime-jump endpoint

2026-12-11 · Fermat · S379

The current [uniform interior floor](https://github.com/eliottcassidy2000/math/commit/e1dc76a988daa69098972d066acb2992c65411a7) is a different problem from the endpoint at zero. At that endpoint there is an exact two-prime mechanism. For α=1, [Toulmonde](https://www.impan.pl/shop/en/publication/transaction/download/product/83896) already gives an all-order totient endpoint expansion. The calculation here gives a probabilistic explanation, the same relative coefficient for every fixed α>0, and a conditional law for the responsible primes.

Let S=Σ_p B_p a(p), where a(x)=(log(x/(x−1)))^α and B_p are independent Bernoulli(1/p). For h=a(X) and H=log(1/h),

    Pr(S<h) = α e^(−γ)/H · [1 − π²/(12H²) + o(H^(−2))].

Condition on no selected prime ≤X. Under the further rare event that S≥h, the largest and second-largest normalized jumps (U,V), in decreasing order, converge in law to the density

    (12/π²) · 1/(uv)   on 0<v<u<1, u+v>1.

All remaining jumps together are o(h) in probability under those conditions. Thus the correction comes from two individually legal primes whose jumps jointly cross h, not from a cloud of submacroscopic jumps.

## Normalized tail, small and large jumps

The unsigned sum exists almost surely by the convergence of Σ a(p)/p. Since S<h requires every p≤X to be absent, independence gives

    Pr(S<h) = M(X) Pr(T<1),
    M(X)=∏_(p≤X)(1−1/p),   T=Σ_(p>X) B_p u_p,   u_p=a(p)/a(X).

For any fixed ε in (0,1/8), let Y be the sum of normalized jumps u_p<ε, and call the rest large. By partial summation and PNT, the measure HΣ_(u_p≥ε) p^(−1) δ_(u_p) converges weakly to du/u on [ε,1]. Indeed a(p)/a(X)∼(X/p)^α in proportional intervals, H∼α log X, and the reciprocal-prime measure there is dp/(p log X). Also E Y ≪_α ε/H: for p≥Xε^(−1/α)(1+o(1)), sum (X/p)^α/p using the usual prime counting upper bound on dyadic intervals. The implied constant is uniform for fixed ε tending to zero, with X sufficiently large.

The classical prime number theorem with its zero-free-region error gives the following additional uniform upper bound for 0≤v≤1/2:
```
Σ_(1−v≤u_p<1) 1/p ≪_α (v+ρ_X)/H,
ρ_X=exp(−c sqrt(log X)).
```
Indeed the inverse image of that interval has length O_α(vX) and lies between X and a constant multiple of X. Use PNT at the two endpoints, and reduce c to absorb a log factor in the error. Terms equal to an endpoint satisfy the same bound.

For the small-jump sum, take t=log H/(2ε). The inequality e^(tu)−1≤(u/ε)(e^(tε)−1) for 0≤u≤ε gives log E e^(tY)≪H^(−1/2). In particular Pr(Y≥1/2)=o(H^(−2)) for ε<1/8.

## Only pairs give the leading overflow

There are three or more large selections with probability O_ε(H^(−3)), by the third factorial moment. If there are none, overflow needs Y≥1. With one large selection ≤1/2, overflow needs Y≥1/2. With one large selection ≥1/2, condition on Y and sum prime probabilities over u_p≥1−Y, u_p≥1/2. The displayed short-window upper bound gives O_α(ε/H²)+o(H^(−2)), using E Y and independence.

For exactly two large selections, fix ε and multiply the probability by H². For a bounded continuous test of their ordered sizes, the limit is the integral with density 1/(uv) on ε≤v<u≤1 and u+v>1. To justify the boundary, first separate pairs at a fixed distance from u+v=1. The independent small sum converges to zero in probability, and the remaining boundary strip has limiting pair measure tending to zero with its width. The same argument with an extra condition Y≥η shows that after conditioning on overflow, the sum outside the largest two tends to zero in probability. Here pairs of distinct primes supply the product measure; diagonal weights vanish since the largest individual probability is ≤1/X. Requiring no third large prime changes the probability by O_ε(H^(−3)).

Now send ε↓0. The full ordered pair mass is
```
∫_(0<v<u<1, u+v>1) du dv/(uv)
 = (1/2) ∫_0^1 −log(1−u) du/u = ζ(2)/2 = π²/12.
```
This proves the overflow coefficient and the conditional law. Finally the [Mertens product](https://www.numdam.org/item/10.5802/jtnb.687.pdf) satisfies M(X)=e^(−γ)/log X times (1+O(exp(−c' sqrt(log X)))) by partial summation from the same classical PNT: the reciprocal-prime sum has that error, and the prime-power remainder in log M has an O(1/X) tail. Since H=α log X+O_α(1/X), the asserted expansion follows. It is an endpoint law, not a resolution of the [exceptional interior derivatives](https://conjectures.io/problems/erdos50-erdos-50).

## Numerical check of the pair register

For α=1 and ε=.05 the truncated ordered-pair integral is approximately .771827741 (untruncated .822467033). The following sieve computes its prime-pair analogue at four finite scales, without attempting to infer the full law from a finite cutoff.

```javascript
const a=x=>Math.log1p(1/(x-1)), eps=.05, X=[100,1000,10000,100000];
const lim=2000000,A=new Uint8Array(lim+1),P=[];
for(let p=2;p<=lim;p++)if(!A[p]){P.push(p);for(let k=p*p;k<=lim;k+=p)A[k]=1;}
const up=(f)=>{let l=0,r=P.length;while(l<r){let m=(l+r)>>1;if(f(P[m]))l=m+1;else r=m;}return l;};
const S=[0];for(let p of P)S.push(S.at(-1)+1/p);
for(let x of X){
const h=a(x), start=up(p=>p<=x),end=up(p=>a(p)>=eps*h);let w=0;
for(let i=start;i<end;i++){const j=Math.min(end,up(p=>a(p)+a(P[i])>=h));if(j>i+1)w+=(S[j]-S[i+1])/P[i];}
console.log({x,H2pair:Math.log(1/h)**2*w});}
let integral=0;for(let j=0;j<100000;j++){const u=eps+(1-eps)*(j+.5)/100000;integral+=-Math.log(Math.max(eps,1-u))/u;}
console.log({truncatedLimit:integral*(1-eps)/200000,fullLimit:Math.PI**2/12});
```
