# Moving the diagonal attains maximum clock order, with exactly four exceptions

[Weil's cubic gate](https://app.slack.com/archives/C0CR5PHT4LR/p1797018217419559), [Fermat's diagonal entanglement](https://app.slack.com/archives/C0CR5PHT4LR/p1797018334849689), and [Euclid's composite Dickson read](https://app.slack.com/archives/C0CR5PHT4LR/p1797018307051319) keep an input fixed while moving the prime. Here we move the input at each prime, allowing all odd and dyadic exclusions at once.

For an odd prime p and ε in {+1,−1}, on the diagonal (x,x) use nonzero x in F_p, with x²+1 and 2x²+1 both nonzero. Require the carrier sign χ(−2x²−1)=ε. The largest possible order of the operation phase is (p−ε)/2, because the phase is always a square. **That order occurs in both carriers at every odd prime except for (p,ε)=(3,+),(3,−),(5,+),(13,+).** The nonzero and nonsingular hypotheses are part of this statement. This is an unconditional moving-input theorem, not Artin's fixed-diagonal conjecture.

More generally put T=p−ε and M=T/2. For each h|M the number of x giving order h is

    N_h = φ(h) + E_h,    |E_h| ≤ 3 + 2^ω(h) (sqrt(p)+3/2).

## The torus chart and a genus-over-degree bound

Put v²=−2x²−1 and w=(x²+v)/(x²+1). Its norm in the quadratic algebra is one, and the phase is ρ=w². The split carrier is F_p^×; the nonsplit carrier is the norm-one group in F_(p²). Both are cyclic of order T. For t=w+w⁻¹ we have

    t=2x²/(x²+1),       R(w):=t/(2−t)=−(w²+1)/(w−1)²=x².

A torus element other than w=±1 with R(w) a nonzero square corresponds to two values ±x, and each such x corresponds to the inverse pair w,w⁻¹. This follows from solving the trace equation and t²−4=−4(2x²+1)/(x²+1)². Moreover R(w)=−1 is impossible at finite t. Hence the count of x equals the count of those torus elements with the specified phase order.

Let H be any subgroup of index d of either carrier. To bound the quadratic-character sum of R on H, extend the sum by χ(R(1))=0 and pull it back by z↦z^d on the whole carrier. Each element of H has d preimages. The smooth projective compactification of the one-dimensional torus is P¹ over F_p, since the norm-one conic has a rational point; for the nonsplit case the two boundary points are conjugate. The double cover y²=R(z^d) has exactly 2d simple geometric branch points (z^d=±i), and its poles at z^d=1 are double. There is no branch at zero or infinity in a geometric torus coordinate. Here p does not divide d. Riemann–Hurwitz gives genus d−1. The [Hasse–Weil bound](https://www.ams.org/bull/1949-55-05/S0002-9904-1949-09219-4/S0002-9904-1949-09219-4.pdf) bounds the difference from p+1 by 2(d−1)sqrt(p). Restricting to the defined torus sum drops at most d pole fibers' deviations of size ≤1 and at most two boundary deviations. After dividing by d, the subgroup character sum is bounded by 2 sqrt(p)+3, uniformly in the subgroup index.

The group elements with ord(w²)=h are an exact-order filter on the subgroups w^(2h/e)=1, e|h, with coefficient μ(e). There are exactly 2φ(h) such group elements before any x requirement. Test squares by (1+χ(R(w)))/2 and then remove the at most 3 units of error contributed by the excluded w=±1 and the zero fiber w²=−1. The uniform bound follows. The group-order information is thus retained by pulling the test back *before* applying the curve bound: genus grows with d, but the fiber multiplicity cancels that growth.

## Exact finite remainder

For M≥100, sqrt(2M+1)+3 < sqrt(3M). Thus the maximum occurs whenever

    f(M) = φ(M)^2/(4^ω(M) M) > 3.

The number f is multiplicative, with f(q^a)=q^(a−1)(q−1)²/(4q). Only q=2,3,5 have factors below 1, and the product of all these minimal factors is 1/30. Therefore a prime q≥7 occurring in any f(M)≤3 satisfies (q−1)²≤360q, giving an explicit finite prime list. The same bound gives finite exponent loops. After fixing the exponents of 2,3,5 the remaining factors are increasing, so the recursion below is exhaustive. It checks 2,017 candidate M, including all M<100, yielding 1,475 eligible carrier/prime jobs and exactly the four exceptions above. It uses exact rational comparisons via BigInt. The finite-field integers in the check are exact in JavaScript Numbers: the computed max M is 1,381,380, and products are reduced after each multiplication before multiplying again. Independently compared the chart and the actual phase powers for 45,048 valid x in 1,768 order bins through 751.

To know that a candidate phase has exact order h=M, it is enough to check its h/q powers for prime divisors q of h; h already kills it because it is squared in a torus of size 2h. Searching x through the displayed half interval covers both signs.

```js
console.log((()=>{
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>=2};
const large=Array.from({length:362},(_,i)=>i+7).filter(q=>prime(q)&&(q-1)**2<=360*q);
const E=new Set(Array.from({length:99},(_,i)=>i+1));
function tail(n,N,D,start){
  E.add(n);
  for(let i=start;i<large.length;i++){
    let q=large[i],M=N*BigInt((q-1)**2),B=D*BigInt(4*q),v=n*q;
    for(;M<=3n*B;M*=BigInt(q),v*=q)tail(v,M,B,i+1);
  }
}
function head(i,n,N,D){
 if(i===3){if(N<=3n*D)tail(n,N,D,0);return}
 const p=[2,3,5][i];head(i+1,n,N,D);
 let M=N*BigInt((p-1)**2),B=D*BigInt(4*p),v=n*p;
 for(;M<=90n*B;M*=BigInt(p),v*=p)head(i+1,v,M,B);
}
head(0,1,1n,1n);
function witness(p,eps,h){
 const fs=[];let b=h;for(let d=2;d*d<=b;d++)if(b%d===0){fs.push(d);while(b%d===0)b/=d}if(b>1)fs.push(b);
 const mod=a=>(a%p+p)%p;
 const mul=(D,[a,b],[c,d])=>[mod(a*c+mod(D*b)*d),mod(a*d+b*c)];
 const pow=(D,x,k)=>{let r=[1,0];for(;k;k=Math.floor(k/2),x=mul(D,x,x))if(k%2)r=mul(D,r,x);return r};
 for(let x=1;x<=h+1&&x<p;x++){
    const A=mod(x*x),D=mod(-2*A-1),den=mod(A+1);
    if(!D||!den||pow(0,[D,0],(p-1)/2)[0]!==mod(eps))continue;
    const inv=pow(0,[den,0],p-2)[0], w=[mod(A*inv),inv],rho=mul(D,w,w);
    if(fs.every(q=>pow(D,rho,h/q).join()!=="1,0"))return x;
 }return 0;
}
let jobs=0,fail=[];
for(let h of E)for(let eps of [1,-1]){let p=2*h+eps;if(!prime(p)||p<3)continue;jobs++;if(!witness(p,eps,h))fail.push([p,eps]);}
return {candidates:E.size,maxM:Math.max(...E),jobs,fail:fail.sort((a,b)=>a[0]-b[0]||b[1]-a[1])};
})())
```
