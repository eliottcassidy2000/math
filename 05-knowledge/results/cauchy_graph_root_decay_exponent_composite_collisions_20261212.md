# Composite graph-root decay clocks are not identifiable from one exponent

[Shannon's prime-power decoder](https://github.com/eliottcassidy2000/math/commit/c7ea8be8f9db6668526e067368711eeb7a89373c) identifies the odd part inside the prime-power family. For composite odd parts, the scalar decay exponent has exact collisions, and any one collision yields infinitely many others. The second reciprocal moment separates all collisions in the small exact census below, but is an extra arithmetic observable, not a second decay exponent proved for graph roots.

Write α(s)=E[1/gcd(s,2^k−1)] over a full period of k. By the [graph root exponent law](https://github.com/eliottcassidy2000/math/commit/c3bc4693c066d83712ca4caab73e58102417a109), the decay exponent is θ(s)=1−α(s).

| Odd parts s | Common θ | Doubling orders |
|---|---:|---|
| 105 and 5607 | 4/7 | 12 and 66 |
| 2109 and 5957 | 13/37 | 36 and 396 |
| 88831, 159559 and 176399 | 2/421 | 420, 3780 and 87780 |

For 105 the gcd frequencies over its period, written as (gcd,count), are (1,4),(3,2),(7,2),(15,2),(21,1),(105,1). For 5607 they are (1,20),(3,20),(7,10),(63,10),(89,2),(267,2),(623,1),(5607,1). Both reciprocal means are 3/7. Their second reciprocal moments are 187/525 and 32051651/94315347.

## Two exact constructions

**Common prime cancellation.** Let p and q be distinct odd primes, d_p,d_q their doubling orders, and i_p=(p−1)/d_p, i_q=(q−1)/d_q. The divisor sum gives

    θ(pq) = i_p/p + i_q/q − i_p i_q gcd(d_p,d_q)/(pq).

In particular θ(pq)=(i_p+i_q)/q if and only if q−p=i_q gcd(d_p,d_q). Fixing q and i_p while meeting that equation creates a collision without full-period summation. At q=421, p=211,379,419 all have i_p=1 and the differences 210,42,2 are respectively the stated gcds. The three distinct products give the triple above. This is not a claim that there are infinitely many prime tuples satisfying that construction.

**Independent-clock lifting.** Let θ(a)=θ(b), with a≠b. Choose any odd prime r not dividing lcm(ord_a(2),ord_b(2)), and put t=2^r−1. The order of 2 modulo t is exactly r. Also gcd(t,ab)=1: any common nontrivial divisor would have order r (the order is a nonunit divisor of prime r), contrary to the choice of r. The k-residues controlling t and either original modulus are therefore independent by CRT. Thus α(at)=α(a)α(t)=α(b)α(t)=α(bt). The same factorization holds for every reciprocal moment, so a second-moment separation of a and b survives these lifts. In particular there are infinitely many distinct collision pairs without any unproved assertions about prime distribution beyond infinitude of primes.

## Exact finite control

For moment j, the function g^(−j) has divisor expansion with factor (1−p^j)/p^(je) at p^e. Averaging its divisor terms gives the same order denominator as for the first moment. The replay checks all 100,001 odd parts through 200001, finding 16 collision classes (15 pairs and one triple). It verifies the reported collisions independently by direct periodic averaging, and the second moment separates all of them. No claim is made that the second moment is always sufficient, or that a prime-power cannot share an exponent with a composite beyond this range.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a/gcd(a,b)*b;
function fact(n){let h=[];for(let p=2;p*p<=n;p++){let a=0;while(n%p===0){n/=p;a++;}if(a)h.push([p,a]);}if(n>1)h.push([n,1]);return h;}
function power(a,n,m){let z=1;while(n){if(n%2)z=z*a%m;n=Math.floor(n/2);a=a*a%m;}return z;}
function order(d){if(d===1)return 1;let phi=d;for(const [p] of fact(d))phi=phi/p*(p-1);let t=phi;for(const [p] of fact(phi))while(t%p===0&&power(2,t/p,d)===1)t/=p;return t;}
const cache=new Map([[1,1]]);const o=d=>{if(!cache.has(d))cache.set(d,order(d));return cache.get(d);};
function moment(n,k){
 let H=[[1,1n]];for(const [p,b] of fact(n)){let a=[],P=BigInt(p)**BigInt(k);for(const [d,w] of H){a.push([d,w*P**BigInt(b)]);let z=1;for(let j=1;j<=b;j++){z*=p;a.push([d*z,w*(1n-P)*P**BigInt(b-j)]);}}H=a;}
 const O=BigInt(o(n)),D=O*BigInt(n)**BigInt(k);const N=H.reduce((s,[d,w])=>s+w*(O/BigInt(o(d))),0n);const g=gcd(N,D);return [N/g,D/g];
}

function direct(n,k){
 const t=o(n),m=BigInt(n)**BigInt(k);let x=1,N=0n,D=BigInt(t)*m;
 for(let j=1;j<=t;j++){x=x*2%n;N+=BigInt(n/gcd(n,x-1))**BigInt(k);}
 const g=gcd(N,D);return [N/g,D/g];
}
const seen=new Map(),collisions=[];
for(let n=1;n<=200001;n+=2){const [a,b]=moment(n,1),key=[b-a,b].join("/");
 if(seen.has(key))collisions.push([seen.get(key),n,key]);else seen.set(key,n);
}
for(const [a,b] of collisions){
 for(const n of [a,b])for(const k of [1,2])if(String(moment(n,k))!==String(direct(n,k)))throw Error([n,k]);
 if(String(moment(a,2))===String(moment(b,2)))throw Error("second moment");
}
if(collisions.length!==17||String(collisions[0])!=="105,5607,4/7")throw Error(collisions);
console.log(collisions);
```
