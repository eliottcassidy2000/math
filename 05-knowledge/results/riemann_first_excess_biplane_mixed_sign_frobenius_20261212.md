# A mixed-CRT-sign Frobenius obstruction for the square-plus-two branch

Let d be odd and v=(d²−d+2)/2. The first-excess Sidon clock of order 2v would project to a (v,d,2) biplane difference set. The square gate for even v leaves d=m²+2 with m odd. On that branch an inversion test on the *signed* norm is blind, but the *periodic* biplane norm gives an infinite exclusion family. In particular, for every prime p≡73 mod 77, **no abelian biplane exists at degree d=p²+2 and order v**. Hence no first-excess Sidon chart in any abelian address group exists at those degrees.

The reduction from first-excess modular rulers to relative difference sets and biplanes, and the exclusions through 10^10, are already in [Gordon, Section III](https://arxiv.org/html/2408.16721v1#S3). The new point here is a uniform composite-quotient obstruction, including an infinite arithmetic progression of prime inputs and explicit degrees beyond that census. This is not a general biplane or girth-six exclusion.

## 1. Contract a biplane and measure the residue classes, not only the variance

Suppose an abelian group of order v contains a (v,d,2) difference set D, meaning every nonzero group element occurs twice as an ordered difference. Let it have a cyclic quotient of order ℓ>1, necessarily ℓ|v, and write k_j for the number of marks of D in quotient fiber j. In the quotient the unsigned norm is

    K K* = m² + 2(v/ℓ) Σ x^j    mod x^ℓ−1,    where K=Σ k_j x^j.

At every nontrivial root ξ of x^ℓ−1 this gives K(ξ)K(ξ⁻¹)=m². Let P be any collection of prime divisors p of m such that some power of p is −1 mod ℓ (the exponent can depend on p). These primes do not divide ℓ, since v≡2 mod p for any odd p|m. In the unramified p-adic root field, the power taking ξ to ξ⁻¹ preserves valuation. Hence each nontrivial K(ξ) has p-adic valuation v_p(m). Fourier inversion, leaving the root-1 term d untouched, gives

    ℓ k_j ≡ d mod B,   where B=∏_(p∈P) p^[v_p(m)].

In particular z_j=(ℓ k_j−d)/B are integers, sum to zero, and are all congruent to c=−d B⁻¹ mod ℓ. Here take 1≤c≤ℓ−1; c≠0 because gcd(d,v)=1 (d is odd and 2v≡2 mod d).

The collision budget at the zero quotient element is Σ k_j(k_j−1)=2(v/ℓ−1). Using 2v−d²=−m², it gives the exact variance identity

    Σ z_j² = ℓ(ℓ−1)(m/B)².

But for any integer z≡c mod ℓ, there is no such integer strictly between c−ℓ and c, so (z−c)(z−c+ℓ)≥0. Sum over all j, cancel the linear term, and obtain the **residue-variance test**

    c(ℓ−c) ≤ (ℓ−1)(m/B)².

When every prime factor of m is self-conjugate on ℓ we may take B=m. The only possible residues are then c=1 or ℓ−1, equivalently d≡±m mod ℓ. In fact equality forces each z_j to be either c or c−ℓ; there is one outlier fiber and all other fibers have equal counts.

For prime ℓ the congruence d≡±m follows already from d²≡m² mod ℓ. But on a composite quotient, **the sign must be the same across all factors**. The parameter identity only gives independent local signs. This is the additional obstruction.

## 2. A composite quotient that rules out an infinite family

Take m=p for a prime p≡73 mod 77. Then p≡3 mod 7 and 7 mod 11. The powers p³ mod 7 and p⁵ mod 11 are −1, so p¹⁵≡−1 mod 77. On the other hand,

    d≡−p mod 7,   d≡+p mod 11.

Indeed p²+p+2≡0 mod 7 and p²−p+2≡0 mod 11. Hence 77 divides v=(d−p)(d+p)/2. Every abelian group of that order has a quotient isomorphic to C_7×C_11 ≅ C_77, by projecting each of its nontrivial 7- and 11-primary parts onto the corresponding prime cyclic group. On this quotient the full test B=p applies. The two signs disagree, a contradiction. Numerically c=43 mod 77 for the whole progression, giving c(77−c)=1462 > 76.

The residue class is coprime to 77, so Dirichlet's theorem supplies infinitely many such primes. For p=73 the excluded degree is 5,331. At p=100,019 it is 10,003,800,363, beyond the cited census. The family is an obstruction to the biplane itself, not merely to its lift. For a first-excess Sidon set in an abelian group, the unique omitted nonzero difference must be the unique involution (every involution is forbidden); quotienting by it gives exactly the required (v,d,2) biplane.

## 3. Why the signed-root test misses this whole branch

For d=m²+2 with m odd, d≡3 mod 8, so v is divisible by 4. Every root of x^v+1 has order divisible by 8. For every odd prime p₀ dividing d, the congruence m²≡−2 mod p₀ gives p₀≡1 or 3 mod 8 by quadratic reciprocity. No power of such a p₀ can be −1 mod 8. Therefore **no** prime divisor of d can send any signed root here to its inverse by Frobenius. This explains why the inversion argument of [Kaczynski](https://github.com/eliottcassidy2000/math/commit/a0808b5714abd2e57e4b6f0816fb767dda73c7dd) and the signed folding argument of [Hadamard](https://github.com/eliottcassidy2000/math/commit/7f9ea70e81b2945d5f7a8969bd27ea51837319d3) do not detect this branch by that route. The periodic fold uses primes dividing d−2 instead of d, and the mixed sign is a genuine CRT issue, not a new local root test at 7 or 11 alone.

## Replay and archive inputs

The replay checks the arithmetic witnesses for 84 primes through 50,000 and the first such prime above 100,000.

* [Modular addresses of fixed Pollock gaps](https://github.com/eliottcassidy2000/math/commit/8985cec7be0efffde86d0b8da682a1c497acf14d) suggested retaining the residue address after centering the inventory.
* [Signed reversal and its lone fixed mode](https://github.com/eliottcassidy2000/math/commit/13056bce069c772f076ee3417a258c3c466cd6fb) suggested removing the root-1 mass before applying the involution to the other modes.
* [The dyadic Legendre tower](https://github.com/eliottcassidy2000/math/commit/50e4176ff5fc0b24d698aa49a891f1e43b0ea832) suggested checking the small 2-adic congruence separately from the odd quotient. The analogy to signed triples is a shared need for compatible marks, not a statement about the level-11 curve or a global shtuka.

```js
function pow(a,k,m){let r=1n;while(k){if(k&1n)r=r*a%m;a=a*a%m;k>>=1n;}return r;}
const isprime=n=>{if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;};
function witness(p){
 const m=BigInt(p),d=m*m+2n,v=(d*d-d+2n)/2n,L=77n;
 const mod=(x,k)=>(x%k+k)%k;
 const inv=Array.from({length:76},(_,i)=>BigInt(i+1)).find(a=>mod(a*m,L)===1n);
 const c=mod(-d*inv,L);
 if(v%L||pow(m,15n,L)!==L-1n||c!==43n||c*(L-c)<=L-1n||mod(d+m,7n)||mod(d-m,11n))throw Error("family");
 return [p,String(d),String(2n*v),Number(c)];
}
const P=[];for(let p=73;p<=50000;p+=77)if(isprime(p)){witness(p);P.push(p);}
let p=73;while(p<=100000||!isprime(p))p+=77;
console.log([P.length,witness(73),witness(p)]);
```
