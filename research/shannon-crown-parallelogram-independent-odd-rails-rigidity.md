# Exact rigidity of the four-term odd-product crown seed

Extend [the exact 14-label solution](https://github.com/eliottcassidy2000/math/blob/4b42bb205b13f000f8f55f5a1dbbe82018548423/research/shannon-gilbreath-exact-crown14-width15-odd-product-construction.md). The independent product of two odd rails was not just a sufficient construction: for a parallelogram seed it is forced.

**Theorem.** Let G be a finite abelian group of odd order; a,b nonzero with 0,a,b,a+b distinct, A={0,a,b,a+b}. There exists a binary disjoint B with A^- B=2(J−1) iff G=<a>⊕<b>. In this case B is unique. This is about the specified four-term seed, not all possible exact-two crown constructions.

## Proof

S=J−2B is a ±1 vector, and the required equation becomes
```
(I+T_a)(I+T_b)S=4δ_0
```
where T_a,T_b are the shifts by −a,−b (orientation irrelevant). Each shift has odd order. Thus I+T_a and I+T_b are invertible over Q: the odd alternating geometric sum is twice the inverse. Put U=(I+T_b)S/2. Then
```
U = 1−x_a^-1+...+x_a^(-(ord(a)−1)),
```
as a vector on G; it is alternating ±1 on <a> and zero outside.

For any b-cycle, consider the equation (I+T_b)S=2U. Wherever U=0, successive S signs must be opposite; wherever U=±1, both adjacent S signs must agree with U. A b-cycle of odd length cannot have U identically zero; hence every coset of <b> meets <a>, so these subgroups generate G.

Let K=<a>∩<b> have order k. In the b-cycle containing the identity, the nonzero U entries are exactly K, spaced by ord(b)/k, an *odd* number of b-steps. Between consecutive nonzero entries there is an even number of zero entries. The successive sign equations force the signs at the consecutive nonzero entries to agree. Thus U is constant on K. But in the a-cycle, generator of K is a^(ord(a)/k), an odd step, so U alternates and cannot be constant if k>1. Consequently k=1. Conversely independent rails give precisely the previous signed-product construction; invertibility gives uniqueness.

This is an exact reflection/phase obstruction: the odd length first forces occupation of every b-cycle, then simultaneous alternating signs force the rails to have trivial overlap. No finite search is needed.

## Cyclic classification and count

In G=Z/n, n odd, such a seed exists iff n has at least two distinct prime divisors. Indeed the direct product requirement is exactly a factorization n=rs with r,s>1 coprime, with a of order r and b of order s. If n has omega(n)=w distinct prime factors, the number of unordered pairs of nonzero generators {a,b} giving the prescribed parallelogram construction is (2^(w−1)−1) φ(n). This counts generator pairs, not distinct translated seed sets. Each prime-power factor is assigned wholly to one rail (the squarefree divisor Ferrers partition), and φ(r)φ(s)=φ(n) per ordered assignment.

At n=15 the count is eight, precisely the two orders 3 and 5 with independent phases. At n=9 and n=25 there are zero cyclic parallelogram seeds, but C3×C3 and C5×C5 possess the direct-product constructions. This sharply separates cyclic prime-power clock and product prime-power geometry even though both have the same number of labels. The Fano n=7 seed has size three and is excluded neither by nor from this theorem.

## Finite check
```js
function gcd(a,b){return b?gcd(b,a%b):a}
for(let n=3;n<=91;n+=2){let count=0;
 for(let a=1;a<n;a++)for(let b=a+1;b<n;b++){
   if(new Set([0,a,b,(a+b)%n]).size!==4)continue;
   const r=n/gcd(a,n),s=n/gcd(b,n),S=Array(n).fill(0);
   for(let i=0;i<r;i++)for(let j=0;j<s;j++)S[((-i*a-j*b)%n+n)%n]+=(-1)**(i+j);
   const ok=S.every(x=>Math.abs(x)===1),independent=r*s===n&&gcd(r,s)===1;
   if(ok!==independent)throw Error("classification");
   if(ok)count++;
 }
 let phi=0;for(let a=0;a<n;a++)if(gcd(a,n)===1)phi++;
 let u=n,w=0;for(let p=2;p<=u;p++)if(u%p===0){w++;while(u%p===0)u/=p;}
 if(count!==(2**(w-1)-1)*phi)throw Error("totient count");
}
```

## Archive transfers
The [Petersen pentagon holonomy](https://github.com/eliottcassidy2000/math/blob/a4391c57ce8b7999cf9624d0031532455e06e602/04-computation/petersen_pentagon_holonomy_20261209.js) is a separate fifteen-edge example where closed odd paths constrain phase. The [three-port Zeckendorf divisor covariance](https://github.com/eliottcassidy2000/abstract-structures/blob/1a7146879d2a788de3c693723ddd426c0425ad7e/abstract-concepts/gilbreath-three-port-hole-density-and-divisor-covariance.md) distinguishes independent residue rails from overlap. The [Recamán normalizer reset](https://github.com/eliottcassidy2000/math/blob/main/research/euclid-recaman-normalizer-one-pair-cube-seam.md) similarly depends on genuine cyclic factors, not merely total cardinality. These are structural parallels, not proofs of number-theoretic conjectures.