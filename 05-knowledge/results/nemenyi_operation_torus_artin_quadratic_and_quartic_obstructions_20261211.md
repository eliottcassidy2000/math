# The quadratic and quartic Artin obstructions in the operation-torus clock

**Proved local statement.** In the [quaternion operation triangle](nemenyi_operation_triangle_quaternion_rank_one_fermat_returns_20261211.md), the 2-primary size of the phase order is read by a rational Legendre symbol at every good prime, whether the torus splits or not. On the square-norm track there is a second exact read. At a=b=2, the second read is the quadratic character of **10**, which explains the half-size clocks at 17, 257, 65537 and the further loss at 31. This does not decide the odd part of the clock order.

## Pinned non-Erdős target

The open [Conjectures.io Artin primitive roots, part i](https://conjectures.io/problems/artinprimitiverootsconjecture-artin-primitive-roots-parts-i) pins the Lean statement `ArtinPrimitiveRootsConjecture.artin_primitive_roots.parts.i`: for every integer a not a square and different from −1 there exists x>0 such that the prime set for which a generates the multiplicative residue group has relative density x. The repo already has [Artin entanglement work](cauchy_tournament_defects_entanglement_artin_20261211.md); the present norm-one-torus calculation is a companion for the operation-triangle phase. It does not prove the pinned statement even for a single marked rational base. Compare the conventional rational primitive-root framework in [Lenstra, Moree and Stevenhagen](https://arxiv.org/abs/1112.4816).

## One quadratic test works in both carriers

Let A=ab, N=(a²+1)(b²+1), L=N−A², and take an odd prime p not dividing NL. Write v²=−L, α=A+v, β=A−v and ρ=α/β. The phase ρ lives in the cyclic norm-one torus of order `T=p−(−L|p)`: in the split case use the first component of the split algebra; in the nonsplit case use the norm-one subgroup of F_(p²)^×. Write χ_T(z)=z^(T/2)∈{±1}. Then

    χ_T(ρ) = (N|p).

In the split case `ρ=α²/N`, directly giving the quadratic character. In the nonsplit case `β=α^p`, so `ρ^(T/2)=α^((1−p²)/2)`; this is the sign `(Norm(α)|p)=(N|p)`. Thus the phase order contains the entire 2-primary part of T if and only if N is a quadratic nonresidue. If the symbol is +1 the phase is a square in its torus and misses at least one factor of 2.

## The square-norm refinement

Suppose N=M² over the integers, with M>0. This includes the recursive diagonal a=b, and more generally pairs with matching squarefree parts of a²+1 and b²+1. Then `ρ=z²` with `z=(A+v)/M` in the same torus. Its quadratic sign is

    χ_T(z) = (2M(M+A)|p).

Indeed set γ=M+A+v. One has Norm(γ)=2M(M+A) and `γ/γ̄=z` by expanding γ². These are units at the indicated good primes: p∤M and (M+A)(M−A)=L. Apply the carrier-independent calculation above to γ. When 4 divides T, the phase ρ loses exactly one factor of 2 from its order iff this second symbol is −1; if it is +1 the loss is at least two. For s=v₂(T)=1, every square has odd order so the distinction between squares and fourth powers disappears; the quadratic sign of z remains valid.

For a=b=2 one has A=4, M=5, L=9. Thus for p∤30 the torus order is `T=p−(−1|p)`, always divisible by four, and the second symbol is `(90|p)=(10|p)`. At 17, 257 and 65537 the torus order is a power of two and `(10|p)=−1` (each is 1 mod 8 and 2 mod 5). It follows **without an order search** that their orders are respectively 8, 128 and 32768. The same symbol explains orders 4 and 64 at 7 and 127; at 31 it is +1 and permits the observed further loss. The earlier computations of first *p-adic* lifts are separate.

The condition `(10|p)=−1` is also exactly the requirement that 10 as an ordinary element of F_p^× have the maximal 2-primary factor of its order. So the torus half-order read and the rational Artin necessary read share a sign even though their odd-group factors (p+1 versus p−1 at nonsplit primes) differ. A concrete next test is to keep this signed class and include a first odd-divisor exclusion at ℓ=3, comparing it separately in the split and nonsplit carriers. That would still test a finite condition, not settle positivity for the full infinite Artin sieve.

## Replay

Check 27,391 local phases with 1≤a,b≤10 and odd primes through 1800; 1,732 of these also test the square-norm refinement with T divisible by four. The remaining printed examples check the Fermat and Mersenne illustrations directly for their 2-primary factors. Computation uses the quadratic algebra even in the split case and does not require choosing a square root modulo p.

```js
function mod(x,p){return (x%p+p)%p}
function mul([a,b],[c,d],L,p){return [mod(a*c-L*b*d,p),mod(a*d+b*c,p)]}
function pow(x,n,L,p){let z=[1,0];for(;n;n>>=1,x=mul(x,x,L,p))if(n&1)z=mul(z,x,L,p);return z}
function leg(x,p){return pow([mod(x,p),0],(p-1)/2,0,p)[0]===1?1:-1}
const isOne=([a,b])=>a===1&&b===0;
function ord2(a,b,p){
 const A=a*b,N=(a*a+1)*(b*b+1),L=N-A*A;
 if(N%p===0||L%p===0)return null;
 const M=p-leg(-L,p),inv=pow([N%p,0],p-2,0,p)[0],r=mul(mul([A%p,1],[A%p,1],L,p),[inv,0],L,p);
 let s=0,t=M;while(!(t%2)){t/=2;s++}
 let y=pow(r,t,L,p),k=0;while(!isOne(y)&&k<=s){k++;y=mul(y,y,L,p)}
 if(k>s)throw Error("outside torus");
 return [s,k,N,A,L,M];
}
function prime(p){for(let d=3;d*d<=p;d+=2)if(p%d===0)return false;return p%2===1}
let tests=0,quarter=0;
for(let p=3;p<=1800;p+=2)if(prime(p))for(let a=1;a<=10;a++)for(let b=1;b<=10;b++){
 const w=ord2(a,b,p);if(!w)continue;
 const [s,k,N,A]=w;
 if((k===s)!==(leg(N,p)===-1))throw Error("half");
 const M=Math.sqrt(N);
 if(Number.isInteger(M)&&s>=2){if((k===s-1)!==(leg(2*M*(M+A),p)===-1))throw Error("quarter");quarter++;}
 tests++;
}
const examples=[7,17,31,127,257,65537].map(p=>[p,...ord2(2,2,p).slice(0,2),leg(10,p)]);
console.log({tests,quarter,examples});
```
