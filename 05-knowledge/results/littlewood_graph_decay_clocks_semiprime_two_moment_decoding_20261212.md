# Two reciprocal clock moments recover every squarefree semiprime

For an odd integer s let G_s=gcd(s,2^k−1), with k uniform over one period of doubling. Write α_j(s)=E[G_s^(-j)] and θ_j=1−α_j. The graph-root decay exponent is θ_1; α_2 is an additional arithmetic read, not a second proved graph-root exponent. [Cauchy's collision census](https://github.com/eliottcassidy2000/math/commit/e9620897b9d281001d60f8399984461c263e4faf) shows that θ_1 can collide on composite inputs.

**The pair (α_1,α_2) is injective on the union of odd prime powers and products of two distinct odd primes.** For a product p q with p<q, the larger prime q always appears in the reduced denominator of θ_1. If p does not appear there, then the reduced denominator of θ_2 contains p². Thus there is an exact decoder, not just a search over possible collisions.

## Semiprime denominators

Let d_p,d_q be the doubling orders, i_p=(p−1)/d_p, i_q=(q−1)/d_q, and g=gcd(d_p,d_q). The two clock indicators have individual means 1/d_p, 1/d_q and product mean g/(d_p d_q). Expanding their product gives

    θ_j = A_p/p^j + A_q/q^j − g A_p A_q/(p^j q^j),
    A_p = i_p(1+p+···+p^(j−1)),  A_q = i_q(1+q+···+q^(j−1)).

At j=1 the numerator over pq reduces mod q to i_q(p−i_pg). Because 1≤i_p g≤p−1, and i_q is prime to q, it is nonzero. This proves that q is visible. The numerator vanishes mod p precisely when q≡i_q g mod p. If that happens, the numerator at j=2 over p²q² reduces mod p to

    i_p[q²−g i_q(q+1)] ≡ −i_p q ≠ 0.

That proves the recovery claim. It also distinguishes the two kinds of first-moment collision: differing squarefree semiprimes must have the same larger prime and each must hide its smaller prime. When p is hidden, set h=(q−i_qg)/p; the first read is exactly (i_q+i_p h)/q. Equality of i_p h is then the precise collision condition at fixed q, not only the h=1 instances.

For prime powers, [Shannon's base-p clock expansion](https://github.com/eliottcassidy2000/math/commit/c7ea8be8f9db6668526e067368711eeb7a89373c) gives θ_1(p^a)=Σ_(j=1)^a i_p/p^(j+max(0,j−w)), where w=v_p(2^(d_p)−1). The denominator is a pure p-power with exponent at least a; the powers in the expansion are strictly increasing, so the last digit does not cancel. This identifies p and a within that family. To collide with the first read of a squarefree semiprime its only prime could be the semiprime's larger prime q, and then the denominator would have to be q itself. This forces a=1. But the semiprime numerator is strictly above i_q, since q−i_qg>0. Hence the two families do not collide with one another even on the first read.

## Two ways to read the whole clock at high exponent

There is also a uniform finite-range result for arbitrary composite s. If s≤B, one sufficiently high moment determines the entire distribution of G_s. For example, take an integer J≥(B/2)log(8B²). Each probability has denominator at most B, since the full period is at most B. For d=1,3,…,B, subtract the exact contributions previously decoded for smaller d and multiply the remainder by d^J. The result differs from Pr(G_s=d) by at most (d/(d+2))^J≤1/(8B²) (with zero tail when there is no larger possible value). Rational numbers with denominators at most B are separated by at least 1/B², so the nearest such rational is unique. This rounding still works if the measured moment has absolute error at most 1/(8 B^(J+2)). The maximum occupied d gives s and its probability is the reciprocal of the full doubling order.

A complementary exact denominator read can be forced with a common exponent. For each prime p≤B set ℓ_p=1+floor(log_p B), and let J be a common multiple of every (p−1)p^(ℓ_p−1), chosen at least max ℓ_p. Then for every s≤B, putting a=v_p(s) and t_p=ord_(p^a)(2) (t_p=1 at a=0), one has

    v_p(α_J(s)) = −J a − v_p(t_p).

Indeed, for T=ord_s(2), the numerator of α_J over T·s^J is Σ_k(s/G_s)^J. Modulo p^ℓ_p the nonunits contribute zero and every unit contributes one. There are exactly T/t_p unit terms. Since 1≤T/t_p≤B, its valuation is strictly below ℓ_p and the congruence determines that valuation exactly. Subtracting the denominator valuations proves the formula. In particular the reduced denominator alone recovers a by dividing its p-adic valuation by J and rounding down. This version is exact but usually uses a much larger exponent than the rounding decoder.

## Extended finite control

The replay checks every pair of entries within each first-moment collision class, rather than comparing only one chosen representative. Through 1,000,001 it finds **52 pairs and two triples** at the first moment and **no surviving collision** at the second. Beyond the proved prime-power and semiprime families, injectivity of the first two moments is still open here.

```js
function scan(B){
 const sp=new Int32Array(B+1),ord=new Int32Array(B+1);ord[1]=1;
 for(let i=2;i*i<=B;i++)if(!sp[i])for(let j=i*i;j<=B;j+=i)if(!sp[j])sp[j]=i;
 const gcd=(a,b)=>{while(b)[a,b]=[b,a%b];return a};
 function fac(n){const F=[];while(n>1){const p=sp[n]||n;let k=0;while(n%p===0){n/=p;k++;}F.push([p,k]);}return F;}
 function pow(a,n,m){let z=1;while(n){if(n%2)z=z*a%m;a=a*a%m;n=Math.floor(n/2);}return z;}
 function op(p,a){let d=p**a;if(ord[d])return ord[d];let t;if(a===1){t=p-1;for(const [z] of fac(t))while(t%z===0&&pow(2,t/z,p)===1)t/=z;}else {t=op(p,a-1);if(pow(2,t,d)!==1)t*=p;}
 return ord[d]=t;
 }
 function moment(n,F,k){
  let T=1,L=[[1,1n]],base=BigInt(n)**BigInt(k);
  for(const [p,a] of F){
   const P=BigInt(p)**BigInt(k),oA=op(p,a),ps=Array.from({length:a+1},(_,j)=>P**BigInt(a-j)),oo=Array.from({length:a+1},(_,j)=>j===0?1:op(p,j));
   T=T/gcd(T,oA)*oA;
   const Z=[];for(const [u,w] of L)for(let j=0;j<=a;j++)Z.push([u/gcd(u,oo[j])*oo[j],w*ps[j]*(j===0?1n:1n-P)]);
   L=Z;
  }
  let N=0n;for(const [u,w] of L)N+=w*BigInt(T/u);let D=BigInt(T)*base,g=gcd(N,D);
  return (N/g)+"/"+(D/g);
 }
 const seen=new Map(), dup=new Map(),pairs=[];
 for(let n=1;n<=B;n+=2){
  const F=fac(n), key=moment(n,F,1),x=seen.get(key);
  if(x===undefined)seen.set(key,n);
  else{
   let z=dup.get(key);
   if(!z){z=new Map([[moment(x,fac(x),2),x]]);dup.set(key,z);}
   const y=moment(n,F,2);if(z.has(y))pairs.push([z.get(y),n,key,y]);z.set(y,n);
  }
 }
 const sizes={};for(const z of dup.values())sizes[z.size]=(sizes[z.size]||0)+1;
 return {B,total:(B+1)>>1,classes:dup.size,sizes,pairs};
}
console.log(scan(1000001));
```
