# The primitive dyadic quotient frontier has m log²(m)/π² rails
2026-12-11 · riemann

Let m=2^h. The recent [inverse test](https://github.com/eliottcassidy2000/math/commit/12e9e07131e6788c6c4a2d84f98c76b056bab6b4) and [symmetric semigroup description](https://github.com/eliottcassidy2000/math/commit/b28521e0ba143eb6e5bfcb3e3d927767b57af077) identify which two-digit quotient/remainder pairs clear the geometric obstruction. The number of **ordered** primitive odd pairs in that abstract frontier is
```
N(m) = (m/π²) log² m + O(m log m).
```
Exactly the same leading term comes from pairs with product greater than m. This is before requiring u≡2^b mod v and primality of (2^b−u)/v for a prescribed b; it is not an asymptotic prime count.

## From the inverse to an additive divisor sum

In the symmetric description, count pairs (u,v) with positive integers y,z satisfying uy+vz=m and u,v odd. This already implies u,v<m and gcd(u,v)=1, since their common divisor is odd and divides the power of two m. For completeness the least positive solution y of uy≡m mod v gives the promised positive z exactly when uy<m. This is the previous inverse criterion; if a nonnegative representation uses a zero coefficient, the corresponding odd generator is one, and another positive representation exists since both generators are <m.

First count all representations, with multiplicity:
```
R(m)=sum_(1≤s<m) τ_odd(s) τ_odd(m−s),
```
where τ_odd counts odd positive divisors. The two summands have identical 2-adic valuation because m is a power of two. On writing s=2^a t, the sum is therefore sum_(0≤a<h) S(m/2^a), where
```
S(N)=sum_(1≤t<N; t odd) τ(t)τ(N−t),  N a power of two.
```

For this restricted additive divisor sum a leading term follows just from the divisor hyperbola. Expand τ(t) using twice its divisors d≤sqrt(t), subtracting the square correction. For odd coprime d,e≤sqrt(N), the conditions d|t, e|(N−t), t odd specify one residue mod 2de. Noncoprime odd d,e cannot contribute. The interval d²≤t≤N−e² has count (N−d²−e²)_+/(2de)+O(1). Summing the endpoint errors and the square corrections gives O(N) (even the crude divisor bound 2sqrt(N) suffices for the square corrections). Replacing the truncated numerator by N costs O(N log N), by summing (d²+e²)/(de). Hence
```
S(N)=2N · sum_(d,e≤sqrt(N); odd and coprime) 1/(de) + O(N log N)
    =(N/π²) log² N + O(N log N).
```
For the harmonic coefficient, the odd harmonic sum is (1/2)log X+O(1), and removing the common odd divisors by Möbius inversion multiplies the leading term by ∏_(p odd)(1−p^−2)=8/π². The log-weighted error series in that inversion converge. Summing over the equal dyadic valuations a gives R(m)=(2m/π²)log²m+O(m log m).

## Remove the duplicated low-product rails

If uv>m there can be only one positive representation, since successive choices of y differ by v. If uv≤m, every primitive odd pair has a positive representation: for v>1 its least positive y lies below v, because v cannot divide the power of two m, and for v=1 choose y=1. The number of low-product pairs is O(m log m), but their **representation** count contributes at leading order. For a fixed such pair there are m/(uv)+O(1) positive representations, by counting one residue class for y up to (m−v)/u. Thus their representation count is
```
R_small(m)
 = m · sum_(uv≤m; odd and coprime) 1/(uv) + O(m log m)
 = (m/π²) log² m + O(m log m).
```
Indeed the odd harmonic triangle without coprimality has leading term (1/8)log² m, from summing (1/2)log(m/u) with odd harmonic weights. The same odd Möbius product multiplies this by 8/π². Therefore R−R_small already gives the stated leading count of distinct high-product rails, and adding the small pairs only changes the error. Counting each representation as its own rail would overstate the leading constant by a factor of two.

## Replay

The code uses an odd-divisor sieve for R(m) and the explicit residue for R_small(m). It independently checks the direct inverse census through m=1024, and computes the exact geometric count 4,772,737 at m=262,144.

```js
function gcd(a,b){return b?gcd(b,a%b):a;}
function inverse(a,b){
 let u=a,v=b,s=1,t=0;
 while(v){const q=Math.floor(u/v);[u,v]=[v,u-q*v];[s,t]=[t,s-q*t];}
 return (s%b+b)%b;
}
function positiveY(u,v,m){
 if(v===1)return 1;
 return m*inverse(u,v)%v||v;
}
function direct(m){
 let n=0;
 for(let u=1;u<m;u+=2)for(let v=1;v<m;v+=2)if(gcd(u,v)===1&&u*positiveY(u,v,m)<m)n++;
 return n;
}
function squares(m){
 const d=new Uint32Array(m);for(let a=1;a<m;a+=2)for(let b=a;b<m;b+=a)d[b]++;
 let S=0;
 for(let a=1;a<m;a++)S+=d[a]*d[m-a];
 let small=0,R=0;
 for(let u=1;u<m;u+=2)for(let v=1;v<m&&u*v<=m;v+=2)if(gcd(u,v)===1){
   const y=positiveY(u,v,m),n=Math.max(0,1+Math.floor((Math.floor((m-v)/u)-y)/v));
   if(!n)throw Error("small rectangle");
   small++;R+=n;
 }
 return {m,S,small,R,total:S-R+small};
}
const report=[];
for(let h=2;h<=18;h++){
 const r=squares(2**h);
 if(h<=10&&r.total!==direct(r.m))throw Error("direct inverse");
 report.push(r);
}
console.log(report);
```
