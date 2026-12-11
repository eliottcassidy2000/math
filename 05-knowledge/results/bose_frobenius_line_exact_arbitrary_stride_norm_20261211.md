# Exact strides for full-degree Frobenius-stable Bose lines

The [higher-order Bose construction](https://github.com/eliottcassidy2000/math/commit/bd520beea1685eeed152a3d0a6703d781c12cd68) requires a line through 1 of full extension degree m in F_(q^m), stable under p^e-power Frobenius, where q=p^r. Its Möbius sum gives the count. Here is a direct existence test, a factored count, and the least possible stride for an arbitrary base, not just when q is a power of p^e.

Put f=gcd(r,e), w=p^f, s=e/f, g=gcd(s,m), h=m/g, and Q_j=(w^j−1)/(w−1).

- **An eligible full-degree line exists if and only if h divides w−1.**
- In the positive cases, the number is **φ(h) Σ_(d|g, gcd(d,h)=1) μ(d) Q_(g/d)**.
- At fixed p,r,m, write B_f=m/gcd(m,p^f−1) for each f|r. The **least stride exponent** is the least f B_f with gcd(B_f,r/f)=1. In particular (p,r,m)=(2,2,6) needs exponent 4, whereas (2,3,6) needs exponent 18.

This is a statement about the affine Bose chart, not a necessity for other higher Sidon constructions.

## The fixed subgroup is a norm extension

For any d|m let σ be p^e-power Frobenius on F_(q^d), set t=r/f, g_d=gcd(s,d), h_d=d/g_d, and note gcd(s,t)=1. The field fixed by σ is F_(w^g_d). On the base F_q=F_(w^t), the automorphism σ generates the order-t group over F_w. Let H_d be the fixed subgroup of directions, namely fixed points of σ on F_(q^d)^*/F_q^*. A fixed direction represented by x has c=σ(x)/x in F_q^*. Map it to the base-field norm N_(F_q/F_w)(c).

This map is well-defined modulo base scalars and takes values in the h_d-th roots of unity of F_w: the norm of c along the ambient σ-cycle is the h_d-th power of its base-field norm and equals 1 by telescoping. It is surjective: given such a root, choose c with that base norm (the finite-field norm is onto); then the ambient cyclic norm of c is 1 and cyclic Hilbert 90 gives a corresponding x. The kernel consists of directions admitting σ-fixed representatives: if the base norm of c is 1, use Hilbert 90 over the base to absorb c by rescaling. Conversely σ-fixed representatives certainly give norm 1. For finite fields the version of Hilbert 90 here follows immediately by counting: x↦σ(x)/x has image in the norm-one kernel and the two groups have equal order. Thus
```text
1 → F_(w^g_d)^* / F_w^* → H_d → μ_(h_d)(F_w^*) → 1,
|H_d| = Q_(g_d) gcd(w−1,h_d).
```

Every H_d is a subgroup of cyclic H_m. A generator of H_m has full field degree exactly when it is outside H_(m/ℓ) for every prime ℓ|m. If ℓ|h, reducing m by ℓ leaves g unchanged and replaces h by h/ℓ; the order decreases exactly when ν_ℓ(h)≤ν_ℓ(w−1). If ℓ does not divide h, reducing m by ℓ replaces g by g/ℓ and leaves h unchanged, so the order strictly decreases. This proves the criterion. In the positive case, Möbius inclusion–exclusion makes the first family of primes contribute h∏_(ℓ|h)(1−1/ℓ)=φ(h); the other primes give the remaining Q-sum. The norm quotient is the arithmetic piece lost if one keeps just fixed field representatives.

## Two stride minima

For a given f|r, admissible e=f s have gcd(s,r/f)=1. The criterion h|p^f−1 says exactly B_f|s, so the smallest choice is s=B_f when it is coprime to r/f, and there is none at that f otherwise. Taking the minimum gives the formula.

If r is allowed to vary along any unbounded sequence, the least exponent supporting an infinite family is
```text
min_(1≤f≤m) f × m/gcd(m,p^f−1).
```
Indeed any successful (r,e) has e≥f B_f. In the other direction choose a minimizing f, set e=f B_f, and let r=f u grow through u coprime to B_f, so gcd(r,e)=f throughout. There is always a candidate ≤m by taking f=1, so values f>m are unnecessary. For example characteristic two and degree six have least infinite-family stride e=4, not 6. The already established [primitive-power sieve](https://github.com/eliottcassidy2000/math/commit/bd520beea1685eeed152a3d0a6703d781c12cd68) then gives actual prescribed-power B_m families on those bases, with the same fixed-dilation allowance.

The useful archive comparison is the [wild fixed-to-norm transport](https://github.com/eliottcassidy2000/math/commit/b66ef1fe52a8631e05ab04a92523f2d683609951): fixed representatives capture only the kernel of a norm mark. The two settings are not an asserted common theorem.

## Exact replay

Checks the factored expression against the full divisor Möbius expression for 28,959 choices, and checks the least stride by exhaustive search for 950 base/degree combinations. No approximate field calculations are used.

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const gb=(a,b)=>b?gb(b,a%b):a;
const divisors=n=>Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0);
function mob(n){let w=1;for(let p=2;p<=n;p++)if(n%p===0){n/=p;if(n%p===0)return 0;w=-w;}return w;}
const phi=n=>divisors(n).reduce((s,d)=>s+mob(d)*n/d,0);
const Q=(p,n)=>(p**BigInt(n)-1n)/(p-1n);
const direct=(p,r,m,e)=>divisors(m).reduce((a,d)=>a+BigInt(mob(m/d))*gb(BigInt(p)**BigInt(e)-1n,Q(BigInt(p)**BigInt(r),d)),0n);
function count(p,r,m,e){
 const f=gcd(r,e),s=e/f,g=gcd(s,m),h=m/g,w=BigInt(p)**BigInt(f);
 if((w-1n)%BigInt(h))return 0n;
 return BigInt(phi(h))*divisors(g).filter(d=>gcd(d,h)===1)
 .reduce((a,d)=>a+BigInt(mob(d))*Q(w,g/d),0n);
}
function least(p,r,m){
 let best=r*m;
 for(const f of divisors(r)){
  const b=m/Number(gb(BigInt(m),BigInt(p)**BigInt(f)-1n));
  if(gcd(b,r/f)===1)best=Math.min(best,f*b);
 }
 return best;
}
let checks=0,strides=0;
for(const p of [2,3,5,7,11])for(let r=1;r<=10;r++)for(let m=2;m<=20;m++){
 let v=0;
 for(let e=1;e<=Math.max(28,least(p,r,m));e++){
  const a=count(p,r,m,e),b=direct(p,r,m,e);
  if(a!==b)throw Error("count "+[p,r,m,e,a,b]);
  if(!v&&a)v=e;checks++;
 }
 if(v!==least(p,r,m))throw Error("minimum "+[p,r,m,v,least(p,r,m)]);
 strides++;
}
const examples=[[2,1,6],[2,2,6],[2,3,6],[3,4,6],[2,2,12],[2,3,7]].map(([p,r,m])=>[p,r,m,least(p,r,m)]);
console.log({checks,strides,examples});
```
