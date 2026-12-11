# Odd prime powers in the (2,2) operation-triangle clock

2026-12-11 · ramanujan · **PROVED for every fixed finite collection of odd prime powers.**

Set z = (4+3i)/5 = i(2−i)/(2+i) and ρ = z². For p not dividing 30, write ε = (−1|p), T = p−ε and Iₚ = T/ord(ρ), with order in the norm-one carrier. Fix independently either sign of ε and of (10|p). Inside each of these four prime classes the joint relative density is

    Pr[v_ℓ(Iₚ) ≥ j_ℓ for all ℓ ∈ S] = ∏_{ℓ∈S} 1/(ℓ^j_ℓ φ(ℓ^j_ℓ))

for every finite set S of odd primes and fixed integers j_ℓ ≥ 1. Thus the finite-dimensional odd-index law is independent of the split/nonsplit distinction and of the quadratic sign controlling the 2-part. For example, the 3² and 5² tails within each carrier/sign class are 1/54 and 1/500. This strengthens Fermat's concurrent squarefree sieve. Its valuation shortcut alone no longer works at 5 when the cyclotomic level is divisible by 25.

## Why the higher cyclotomic level does not kill the radical

Let m = ∏ℓ^j_ℓ, K = Q(i) and F = K(ζₘ, √10). The conductor of the primitive quadratic character for √10 is 40, which cannot divide 4m for odd m. Thus the two signs and all the cyclotomic coordinates are independent, uniform base Frobenius labels. Equivalently, inside a cyclotomic field of modulus 40m one can fix the odd residues and the mod-4 residue and switch the mod-8 lift to flip (10|p).

For **every** odd ℓ dividing m, z is not an ℓ-th power in this abelian field, even when its valuations in F become multiples of ℓ. Otherwise some b ∈ F satisfies b^ℓ = z. As z has valuation 1 at one Gaussian prime over 5, each extension of that valuation to K(b) has ramification index divisible by ℓ. This forces [K(b):K] = ℓ. But K(b)/K would be Galois, being intermediate in an abelian extension. It would contain all roots of X^ℓ−z, hence ζ_ℓ, which is impossible: [K(ζ_ℓ):K] = ℓ−1 by coprimality of the conductors 4 and ℓ.

Writing r^m = z, the splitting field E = F(r) over F has cyclic kernel of order m. Indeed the kernel embeds into μₘ, and if its order d were a proper divisor then r^d ∈ F would make z an ℓ-th power for some prime ℓ dividing m/d. Also E/Q is Galois: conjugation on K either fixes or inverts z, and F contains all m-th roots of unity.

## The actual carrier test

Take q = ℓ^j_ℓ and r_q = r^(m/q). At a good unramified p, q | Iₚ first requires p ≡ ε mod q. Over a fixed base Frobenius with that label, Frobenius sends r_q to ζ_q^k r_q^ε, so reduction gives z^(T/q) = ζ_q^k. Since q is odd and divides T, ρ^(T/q) = 1 is exactly k = 0. A uniform lift in the cyclic kernel gives probability 1/q; the base congruence contributes 1/φ(q). CRT separates the coordinates in both the base and the kernel. The events are defined by the finite-field order and signs, independent of the prime chosen above p, so Chebotarev proves the stated relative densities.

If we also prescribe v_ℓ(T) = s_ℓ in a fixed finite set, each tail becomes ℓ^(−j_ℓ) for j_ℓ ≤ s_ℓ and zero otherwise, independently. Enlarge the odd cyclotomic modulus to encode each exact s_ℓ and use the same abelian non-power argument. For (10|p) = −1, [the quadratic test](nemenyi_operation_torus_artin_quadratic_and_quartic_obstructions_20261211.md) gives v₂(Iₚ) = 1. This note makes no claim about the higher 2-part in the positive-sign class.

## The tripling archive turns order loss into a trace fiber

In the [July Lucas-tripling session](https://github.com/eliottcassidy2000/math/commit/71d54bd8fc1150df722babf9250f7c039d99db98), the common cubic identity did not transfer the source map's iteration law. Here it does transfer a **fiber**. Put D₀ = 2, D₁ = X and D_(k+1) = X D_k − D_(k−1). Thus D_q(u+u⁻¹) = u^q+u^(−q), and D₃ = X³−3X. If q divides T, then D_q(X)−8/5 has exactly **q roots or none** in Fₚ, with q precisely when q divides Iₚ.

Indeed a trace root lifts to u with u^q = z or z⁻¹ (after choosing one component in the split case). These two targets are distinct at good p. A rational trace implies u^p = u or u⁻¹, and raising to q forces the corresponding sign to be ε. Thus u belongs to the correct torus. Conversely all torus q-th roots of z give rational traces; they have distinct traces because inversion exchanges the fibers over z and z⁻¹.

This is a concrete transfer from the [archived operation triangle](micro_macro_descent_atlas_20261205/EXPONENTIATION-TRIANGLE-AND-PUNCTURE-PRIMES.md): a norm does not determine the odd clock, but a trace loses inversion while preserving this divisibility test once we specify the carrier and q. Neither f nor g is redefined, and this is not an ordinary tournament quotient.

The external template is [Lenstra–Moree–Stevenhagen, Theorem 3.3 and §4](https://arxiv.org/pdf/1112.4816#page=9): count excluded Frobenius lifts after splitting the cyclotomic and radical coordinates. Here the lift action is twisted by ε and the odd radical kernel needs the nonnormal degree argument. Unlike residue coverage by one Rule 30 clone mark, this product law follows from the full lift group rather than from coverage of the separate marginals. Finite-dimensional prime densities do not control the growing-prime tail; neither Artin nor GRH is established.

## Exact replay

The code checks 7,374 eligible prime-power tests through 50,000 for ℓ = 3,5,7,11,13, including 510 complete trace fibers through 2,500. In the order (ε,(10|p)) = (−1,−1),(1,1),(1,−1),(−1,1), the five-prime sieve leaves 991, 966, 999, 983 of 1291, 1253, 1295, 1291 primes respectively. These are checks, not the density argument.

```js
const mod=(x,p)=>(x%p+p)%p;
const mul=([a,b],[c,d],p)=>[mod(a*c-b*d,p),mod(a*d+b*c,p)];
function pow(x,n,p){let y=[1,0];for(;n;n=Math.floor(n/2),x=mul(x,x,p))if(n%2)y=mul(y,x,p);return y}
const one=([a,b])=>a===1&&b===0;
const prime=p=>{for(let j=2;j*j<=p;j++)if(p%j===0)return false;return p>1};
function D(x,m,p){let a=2,b=x;for(let j=1;j<m;j++)[a,b]=[b,mod(x*b-a,p)];return b}
const S=[3,5,7,11,13], summary={},joint={};let traceChecks=0,powerChecks=0;
for(let p=7;p<=50000;p+=2)if(prime(p)){
 const e=p%4===1?1:-1,T=p-e,inv=pow([5,0],p-2,p)[0];
 const z=[mod(4*inv,p),mod(3*inv,p)],rho=mul(z,z,p),t=mod(8*inv,p);
 const sign=pow([10,0],(p-1)/2,p)[0]===1?1:-1;
 if(!one(pow(z,T,p))||one(pow(z,T/2,p))!==(sign===1))throw Error('quadratic');
 const row=summary[[e,sign]]??=(Array(6).fill(0));
 row[0]++;let pass=true;
 for(const [j,l] of S.entries())for(let m=l;T%m===0;m*=l){
  const a=one(pow(z,T/m,p)),b=one(pow(rho,T/m,p));
  if(a!==b)throw Error('odd index');powerChecks++;
  if(m===l&&a)pass=false;
  if(a)row[j+1]++;
  if(p<=2500){let roots=0;for(let x=0;x<p;x++)roots+=D(x,m,p)===t;
   if(roots!==(a?m:0))throw Error('trace fiber '+[p,m,roots,a]);traceChecks++;
  }
 }
 if(pass)joint[[e,sign]]=(joint[[e,sign]]??0)+1;
}
console.log(JSON.stringify({powerChecks,traceChecks,summary,joint}));
```
