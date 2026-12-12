# Cyclotomic seam kernels: composite sheets and exact mixed-length nilpotence

**Proved for marked finite cyclic port actions.** Extends the [prime-sheet overlap](https://github.com/eliottcassidy2000/math/commit/2a78856b7bcf6b912074be9c3482d467306fe81f) and Littlewood’s [mixed upward-transfer witness](https://github.com/eliottcassidy2000/math/commit/262056b5ced678ccc07267555b74cbb4fbbdb58c). The Smith invariants of the integral evaluation map are classical; see [Mahatab–Sampath, Chinese remainder theorem for cyclotomic polynomials](https://arxiv.org/abs/1401.7696). The focus is the kernel’s behavior under composition and the sharp mixed-length upper bound.

## 1. All cyclic orders, arbitrary precision, equal-length regular orbits

Let R=ℤ[x]/(x^n−1). Read a marked cyclic coefficient vector in every cyclotomic factor ℤ[x]/Φ_d for d|n, reducing each factor modulo the rational integer q. For a prime ℓ with a=v_ℓ(n), k=v_ℓ(q), the ℓ-part of the size of each nonempty fiber is

    ℓ^( ∑_(i=1)^min(a,k) n/ℓ^i ).

The hidden kernel has square zero over ℤ/q for **every** n and q≥2. For r equal-length orbits the same kernel in the commuting matrix ring is square-zero and the exponent of the fiber size is multiplied by r². Adding f fixed ports contributes rf·min(a,k) to each ℓ-exponent, still with square zero.

Proof first at n=ℓ^a. Divide f=f₀+Φ_(ℓ^a) g monically, deg f₀<φ(ℓ^a). The highest sheet reads f₀. Subtract its remainders from every lower sheet; those now read ℓ times the lower evaluation of g, since Φ_(ℓ^a) is the norm sum over the order-ℓ subgroup and is literally ℓ at lower roots. Thus the Smith list is the top identity followed by ℓ times the list for ℓ^(a−1). Recursion gives elementary powers ℓ^j with multiplicity φ(ℓ^(a−j)), 0≤j≤a. An evaluation modulo ℓ^k loses min(j,k) digits from that entry. Summing by levels gives the formula.

Writing N=Φ_(ℓ^a) in the group ring, a hidden element is N g modulo ℓ^k with g hidden at precision ℓ^(k−1) for the shorter rotation. Since N²=ℓN and N times a polynomial depends only on its lower-ring class, the product of two such elements vanishes by induction on k (or a); at k=1 the scalar ℓ already kills the product. This proof explains the hidden-digit recursion without any division by ℓ in the coefficient ring.

For n=ℓ^a m, with ℓ∤m, faithfully flat unramified extension of ℤ_ℓ to a ring containing all m-th roots splits the tame characters into m summands. In each tame summand the cyclic ℓ-part and its sheet reads are exactly the ℓ^a evaluation above. Unit rescalings of the roots do not alter a kernel. Thus square-zero descends, and the elementary valuations have m times the prime-power multiplicity. Chinese remaindering the modulus combines the primes. With fixed ports, the lower block has the extra scalar n on the invariant orbit sums, giving the stated rf term. Hidden fixed-to-regular and fixed-to-fixed blocks vanish; in a product the remaining mixed block factors through the augmentation of a hidden regular block, which is zero modulo q. This covers mixed lengths 1 and n only; more intermediate lengths change the result.

## 2. Mixed prime-power lengths: complete classification of hidden paths mod p

Now take orbit lengths p^a for a in a finite nonempty set A, with arbitrary positive multiplicities, and read **unscaled** cyclotomic coordinates on each orbit modulo p. Let K be the kernel of the induced ring map on commuting endomorphisms. Write s=|A|. With the convention that the zero ideal has nilpotence index one,

    nilpotence index of K = s if 0∈A, and s+1 otherwise.

More precisely, a sequence of blocks can have a nonzero product only when its length exponents strictly increase, except for a possible **first** nonincreasing arrow into a positive exponent. Every such sequence admits a nonzero product.

**Local cost.** Put t=x−1 after reduction modulo p, so the length-p^a orbit is F_p[t]/t^(p^a). A commuting arrow is determined by the image of 1. Its least possible t-order for a hidden nonzero arrow from a to b is

    p^b−p^a      if b>a,
    p^b−p^(b−1)  if 1≤b≤a,
    infinity     if b=0≤a.

For an upward arrow, the norm embedding from the smaller orbit is t^(p^b−p^a); at common integral roots it contributes the factor p^(b−a), so every upward arrow is hidden. For a downward or same-size arrow, the target polynomial is unscaled in the common sheets. The top cyclotomic reduction is exactly mod t^φ(p^b); this includes all lower conditions. At b=0 the target sheet reads the full coefficient.

**Path classification.** Composition adds the lower bounds on t-order at each step, with truncation at the current orbit length. If one or more consecutive rises end at a and a nonincrease to b follows, the accumulated order is already at least p^a−p^(a−1)≥p^(b−1); the nonincrease adds p^b−p^(b−1) and kills the composite. If the first nonincrease lands at positive b, a second consecutive nonincrease is killed by the same inequality. Thus a surviving path has only rises, or one initial nonincrease followed by rises. Conversely choose the monomial of exactly the indicated cost at each step. On rises the exponent differences telescope, preserving the positive slack below the current length. The optional initial nonincrease leaves slack p^(b−1)>0. These choices construct all asserted nonzero paths. An arbitrary product of hidden matrices is a sum over such block paths, proving the sharp upper bound. A strictly ascending path through all levels gives s−1 arrows. When the least level is positive, prepend a hidden endomorphism there to attain s. When 0 is present, an initial nonincrease cannot land at 0, so it cannot exceed s−1 arrows. This sharpens, rather than contradicts, the upward witness.

**Consequence for gluing.** Equal-length hidden corrections may be transported additively with no mutual product. In mixed-depth charts, ascending hidden transports can persist through an entire ladder; retaining a conductor cardinality is not a substitute for the order of the marked transitions. The calculation is at precision one for arbitrary mixed lengths, not a classification at higher precision or a global construction.

## Exact replays

First replay: all 667,940 scalar coefficient/modulus cases for the specified cyclic orders including 6 and 12, independently taking polynomial remainders in all sheets. Enumerates every pair in each hidden kernel to check its square. Second replay tests the mixed path law on all 508 nonempty level subsets of {0,…,6} at four primes.

```js
const phi=new Map();
function div(f,g,q=0){const a=f.slice(),b=Array(Math.max(0,f.length-g.length+1)).fill(0);
const mod=x=>q?(x%q+q)%q:x;
for(let k=f.length-g.length;k>=0;k--){const t=a[k+g.length-1];b[k]=t;for(let j=0;j<g.length;j++)a[k+j]=mod(a[k+j]-t*g[j]);}
return [b,a.slice(0,g.length-1)];}
function cyclo(n){if(phi.has(n))return phi.get(n);
let f=Array(n+1).fill(0);f[0]=-1;f[n]=1;for(let d=1;d<n;d++)if(n%d===0)f=div(f,cyclo(d))[0];phi.set(n,f);return f;}
let total=0;
for(const [n,q] of [[4,2],[4,4],[8,2],[8,4],[9,3],[6,6],[12,2],[12,3]]){
const D=Array.from({length:n},(_,i)=>i+1).filter(d=>n%d===0).map(cyclo);
const hist=new Map(), K=[];
for(let x=0;x<q**n;x++){let z=x,a=[];for(let j=0;j<n;j++){a.push(z%q);z=Math.floor(z/q);}
const r=D.flatMap(f=>div(a,f,q)[1]),key=r.join(",");hist.set(key,(hist.get(key)||0)+1);if(r.every(x=>x===0))K.push(a);total++;}
let size=1;for(let p=2;p<=q;p++)if(Array.from({length:p-2},(_,i)=>i+2).every(d=>p%d)&&q%p===0){
let u=n,v=q;while(u%p===0&&v%p===0){u/=p;v/=p;size*=p**u;}}
if([...hist.values()].some(v=>v!==size))throw Error("fiber "+[n,q,size]);
for(const a of K)for(const b of K)for(let j=0;j<n;j++)if(a.reduce((s,x,i)=>s+x*b[(j-i+n)%n],0)%q)throw Error("square");
console.log(n,q,hist.size,size);
}
console.log(total);
```

```js
function paths(p,levels){
const L=a=>p**a, c=(a,b)=>b>a?L(b)-L(a):b?L(b)-L(b-1):Infinity;
let max=0,nz=0,zero=0;
function visit(t,d,k){if(k>levels.length+1)throw Error("unexpected length");max=Math.max(max,k);
 for(const b of levels){const z=d+c(t,b);if(z<L(b)){nz++;visit(b,z,k+1)}else zero++;}}
for(const a of levels)visit(a,0,0);
return [max,nz,zero];}
let n=0;
for(const p of [2,3,5,7])for(let m=1;m<128;m++){
 const A=Array.from({length:7},(_,i)=>i).filter(i=>m&(1<<i));
 const [r]=paths(p,A),want=A.length-(A[0]===0?1:0);if(r!==want)throw Error([p,A,r,want]);n++;
}
console.log(n);
```
