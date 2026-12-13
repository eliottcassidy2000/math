# Prime square-sum exits and a reciprocity obstruction to Erdős–Straus square rows

**Atlas intake.** Start from [square-sum endpoints](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/square-sum-endpoints) and [divisor symmetry and unit quotients](https://github.com/eliottcassidy2000/abstract-structures/tree/main/concepts/divisor-symmetry-unit-quotient). The [first-25 atlas](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/first25_prime_pi_840_clock_20261204/README.md) records the isolated prime 43 and its later contact 101. The [Ogg square-sum control](https://github.com/eliottcassidy2000/math/blob/main/05-knowledge/results/session32_square_monster_20261023/PRIME_BLOCK_CARDINALITY_HOSTILE.md) says to retain the actual prime labels. This session compares the same literal square seam to the [divisor Cayley test](https://github.com/eliottcassidy2000/math/blob/6284b3363e86c28df8ebc5855b882a4ea58146a1/research/erdos_straus_divisor_residue_cayley_graph_20261213.md), not to ordinal labels or group names.

## Exact first exits and their directional test

Freeze the first 25 primes and join distinct vertices when their sum is square. Precisely 37, 43 and 67 are isolated. Their least prime neighbors outside the bank are respectively 107, 101 and 257, via square roots 12,12,18. For a contact p+q=(2k)^2, test x=k² as a proposed denominator of 4/p, with modulus q=4x−p. The same x can also be tested against 4/q, with modulus p.

| p | first q | x | completes 4/p? | completes 4/q? |
|---:|---:|---:|---|---|
| 37 | 107 | 36 | no | yes |
| 43 | 101 | 36 | no | no |
| 67 | 257 | 81 | no | no |

In the reverse positive case, 4/107=1/36+1/107+1/3852. The first exit for each isolated port has q>2p, so the three forward x's already lie outside the *smallest* denominator range x≤3p/4. The negative table is stronger than that range failure: none can even be used in an unordered representation of 4/p. Do not read undirected square adjacency as symmetric solvability.

## Reciprocity certifies entire banks of dead rows

**Proposition.** Let p be prime with p≡1 mod 4, let p∤k and k²>p/4. If every prime divisor ℓ of k satisfies (ℓ/p)=+1, then the denominator x=k² cannot occur in a positive-integer Erdős–Straus solution for p, regardless of the order of denominators. The modulus a=4k²−p need not be prime.

**Proof.** Write b=px, a=4x−p. If 4/p−1/x=1/y+1/z, then (ay−b)(az−b)=b²; both factors are positive. A divisor t of b² with t≡−b mod a is necessary and sufficient (its complementary divisor has the same residue since b is a unit). With t=p^j e, e|x², j=0,1,2, divisor complementation reduces the test to e/x≡−1 or −1/p mod a. Since the ratios of divisors of x equal the residues e/x, and the set is inverse-closed, this is exactly the test for a quotient equal to −1 or −p. Compare the standard [Elsholtz–Tao Type I/II decompositions](https://doi.org/10.1017/S1446788712000468).

Now take the Jacobi character modulo the positive odd a, which is 3 mod 4. For an odd ℓ|k, quadratic reciprocity and a≡−p mod ℓ give
```
(ℓ/a) = (−1/ℓ)(a/ℓ) = (p/ℓ) = (ℓ/p).
```
For ℓ=2|k, a≡−p mod 8 and the supplementary law gives the same equality. All divisor quotients of x therefore have character +1. Both targets have character −1: (−1/a)=−1 and p≡4k² mod a gives (p/a)=+1. Hence neither type passes. The criterion is one-way; an inert prime factor of k is not a positive construction.

## How many eligible rows can be crossed off in advance?

Fix a set S of s≥2 distinct primes, and restrict p to p≡1 mod M with M=8 times the product of odd primes in S. In this progression every factor in S splits for the character (·/p). Among viable smallest-denominator rows p/4<x≤3p/4, the number of dead rows supplied by x=∏(ℓ in S)ℓ^(2eℓ), eℓ≥0, is
```
(log 3) (log p)^(s−1) / ((s−1)! ∏(ℓ in S)(2 log ℓ)) + o((log p)^(s−1)).
```
Here the count is of proposed x values, not prime solutions or the natural density of counterexamples. For S={2,3}, all primes p≡1 mod 24 have asymptotically log(p)/(4 log 2) such rows.

For completeness, put Aℓ=2logℓ and T=log(p/4). Count nonnegative exponent vectors with T<∑eℓAℓ≤T+log 3. For two primes, fix the first exponent. Apart from O(1) boundary exponents, the second exponent exists precisely when an irrational rotation (step A₁/A₂) lands in an interval of length log(3)/A₂; at most one is possible because A₂≥log 4. Irrational rotation is equidistributed uniformly in the initial phase (geometric sums for Fourier modes, then continuous upper and lower approximations of the interval). This gives the base count. Induct by summing the lower-dimensional asymptotic over the last exponent; the main sums of powers are Riemann sums and the error is o(T^(s−1)), by splitting off bounded residual T and then using a uniform relative error for all larger residual T. Distinct exponent vectors give distinct rows by unique factorization. This produces arbitrarily high fixed powers of log(p) as dead-row lower bounds in fixed progressions, not a density-one obstruction for all rows.

## Replay

The first-exit census checks each earlier candidate. The character criterion is also cross-checked on 37,971 eligible rows over the 2,549 primes p≡1 mod 4 through 50,000. This is an independent residue-quotient check, not the proof of the reciprocity proposition.

```js
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const square=n=>Number.isInteger(Math.sqrt(n));
const div=n=>{const D=[];for(let d=1;d*d<=n;d++)if(n%d===0){D.push(d);if(d*d<n)D.push(n/d);}return D;};
const pm=(a,e,p)=>{let r=1;while(e){if(e%2)r=r*a%p;a=a*a%p;e=Math.floor(e/2);}return r;};
const edges=(p,k)=>{const a=4*k*k-p,D=div(k*k),r=[];for(const u of D)for(const v of D)
 for(const s of [-1,-p])if((u-s*v)%a===0)r.push([u,v,s]);return r;};
const bank=Array.from({length:98},(_,i)=>i+2).filter(prime);
const isolated=bank.filter(p=>!bank.some(q=>p!==q&&square(p+q)));
const out=isolated.map(p=>{
 let k=1;while(4*k*k-p<=97||!prime(4*k*k-p))k++;
 const q=4*k*k-p;return [p,q,k,edges(p,k).length,edges(q,k).length];
});
let checked=0,shores=0;
for(let p=5;p<=50000;p+=4)if(prime(p)){
 shores++;
 for(let k=Math.floor(Math.sqrt(p/4))+1;k*k<=3*p/4;k++){
   const L=div(k).filter(prime);
   if(L.every(l=>pm(l,(p-1)/2,p)===1)){
     if(edges(p,k).length)throw Error([p,k]);
     checked++;
   }
 }
}
console.log(JSON.stringify({bank,isolated,out,shores,checked}));
```
