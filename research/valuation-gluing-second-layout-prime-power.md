# The second shifted-gluing price at prime-power sizes

Write L(A)=lcm_i ∏_(j≠i)|a_i−a_j| for n distinct integer shifts. This is the integer part of the sharp gluing constant and the largest Smith invariant of the Vandermonde read. [Gauss's one-hole identity](https://github.com/eliottcassidy2000/math/commit/f77d9a6f5102c77582639b2a7e0d57ea0b23632c) gives cost multiplier n/gcd(n,h) when the hole is h in [0,n]. The following exact bounds apply beyond the one-hole family:

1. For **n=p^e**, the least L strictly above (n−1)! is **p(n−1)!**. Removing h=n/p from [0,n] attains it. The general odd composite case with multiple prime divisors is not asserted here.
2. For **every n≥3**, if the n shifts form a complete residue system modulo n and are not consecutive, the least possible L is **(n+1)(n−1)!**. Up to translation the unique layout at that price is {0,2,3,…,n−1,n+1}.
3. For n=p^e, the condition that L/(n−1)! is a p-unit is equivalent to being a complete residue system modulo n. Thus statements 1 and 2 give different exact successive price tiers depending on whether the p-part may grow.

## The prime-power local criterion

The [interpolation denominator identity](https://github.com/eliottcassidy2000/math/commit/ca4d3a26992fb8975f494e2f6e2b032aeb328513) shows that (n−1)! divides L (apply it to the integer value list of binom(T,n−1)). Suppose n=p^e and the p-adic exponent of L is the baseline v_p((n−1)!). At a mod-p class of size b, the contribution from its own members to the p-adic row exponent is b−1 plus the row exponent of those b integers after dividing out the first p. Some row in this class therefore has valuation at least b−1+v_p((b−1)!), using the universal factorial divisibility for the class. If b>n/p this is strictly larger than
```
v_p((n−1)!) = n/p−1 + v_p((n/p−1)!).
```
So every class has size n/p. The same equality must hold on each rescaled class, and induction forces exactly one shift in every residue modulo p^e. Conversely a complete residue system gives exactly n/p^j shifts matching any given one modulo p^j for j≤e and no further collisions. Each row valuation is precisely v_p((n−1)!), by summing the counts minus one. Thus any noncomplete layout pays a factor divisible by p.

## The second price inside complete residue systems

Translate so the least shift is 0 and let the diameter be D. Let P₀,P_D denote the derivative magnitudes at the endpoints and set F=(n−1)!.

If D≥2n, order the internal shifts a_i, 1≤i≤n−2. Then a_i lies in [i,D−(n−1−i)]. For t=min(i,n−1−i), the product a_i(D−a_i) is at least t(D−t), by concavity on that interval. Its ratio to i(n−1−i) is at least D/(n−1). The two endpoints themselves contribute D²/(n−1)² to P₀P_D/F², so
```
max(P₀,P_D)/F ≥ sqrt(P₀P_D)/F ≥ (D/(n−1))^(n/2) > n+1.
```
The last inequality follows from D≥2n, checking n=3,4,5 directly and using 2^(n/2)≥n+1 at n≥6.

For D<2n write D=n+q−1. Consecutive layouts have q=0; q=1 is impossible for a complete system because 0 and n repeat a residue. If q≥2, each candidate residue j∈[0,q−1] is represented either by j or by j+n. All other residues have only the low representative. The left endpoint product over F is a product of (n+j)/j over the raised residues, with 0 not raised. Upon reflection in D the raised residues are exactly the reflected unraised ones in that same range. The two counts of factors therefore sum to q, and every factor is at least 1+n/(q−1). Consequently
```
max(P₀,P_D)/F ≥ (1+n/(q−1))^ceil(q/2).
```
For q≥3 this is greater than n+1. To see it, set u=q−1 and k=ceil((u+1)/2). For u=2,3 expand the square, using n≥u+1. For u≥4, the ratio (1+n/u)^k/(n+1) is strictly increasing for n≥u+1 (differentiate its logarithm), and its value at n=u+1 is greater than 2^k/(u+2)≥1. Thus equality at price (n+1)F is possible only for q=2. Then the endpoints uniquely prescribe the representatives of 0 and 1, giving {0,2,…,n−1,n+1}.

This layout attains the price: its two endpoint derivative products are (n+1)F. For an interior i, the ratio of (n+1)F to its derivative product is exactly
```
(i−1)(n−i) binom(n+1,i)/n
 = (n+1) binom(n−1,i−1) − binom(n+1,i),
```
a positive integer. It follows that the whole lcm equals (n+1)F. For prime-power n, the complete-system price is greater than pF and every noncomplete layout pays at least pF. Gauss's one-hole formula gives the stated attaining example.

## Archive cues

- [De-factorialized Vandermonde](https://github.com/eliottcassidy2000/math/commit/ff461dd2f32ab707bc1339853865d322549b458f): remove the universal factorial to compare the genuinely variable arithmetic price.
- [Balanced metagraph carriers](https://github.com/eliottcassidy2000/math/commit/593d2eca05db5d95622daceb34702ccbca618d4f): count ports by a balanced quotient rather than enumerate full layouts; here balance propagates recursively down the p-adic residue tree.
- [Balanced-core occupancy recursion](https://github.com/eliottcassidy2000/math/commit/b4c92f469e7b5c14ebb6fe4024a631d2304c515b): track a change at each occupancy layer separately. Here a single oversized residue class triggers an extra p before any deeper valuation is read.

## Exact replay (JavaScript)
```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const f=n=>{let x=1n;for(let i=1;i<=n;i++)x*=BigInt(i);return x;};
function L(A){let l=1n;for(const a of A){let u=1n;for(const b of A)if(a!==b)u*=BigInt(Math.abs(a-b));l=l/gcd(l,u)*u;}return l;}
const pp=new Map([[3,3],[4,2],[5,5],[7,7],[8,2],[9,3],[11,11],[13,13],[16,2],[17,17],[25,5],[27,3],[49,7]]);
let layouts=0,complete=0,primePower=0,examples=0;
for(let n=3;n<=12;n++){const fact=f(n-1),A=[0];function go(k,j){
 if(k<n){for(let a=j;a<=n+5-(n-k-1);a++){A[k]=a;go(k+1,a+1);}return;}
 const l=L(A),c=l/fact;
 if(l%fact)throw Error(A);
 layouts++;
 const distinct=new Set(A.map(t=>t%n)).size===n;
 if(distinct&&A[n-1]>=n){
  if(c<BigInt(n+1)||c===BigInt(n+1)&&!(A[n-1]===n+1&&A[1]===2&&A[n-2]===n-1))throw Error(A);
  complete++;
 }
 if(pp.has(n)){
  if((c%BigInt(pp.get(n))!==0n)!==distinct||(c>1n&&c<BigInt(pp.get(n))))throw Error(A);
  primePower++;
 }
 }
 go(1,1);
}
for(let n=3;n<=80;n++){
 const A=[0,...Array.from({length:n-2},(_,i)=>i+2),n+1];
 if(L(A)!==BigInt(n+1)*f(n-1))throw Error(n);examples++;
 if(pp.has(n)){
  let p=pp.get(n),B=Array.from({length:n+1},(_,i)=>i).filter(i=>i!==n/p);
  if(L(B)!==BigInt(p)*f(n-1))throw Error(n);examples++;
 }
}
return {layouts,complete,primePower,examples};
```
