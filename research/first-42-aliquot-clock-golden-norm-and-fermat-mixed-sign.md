# Two proof transfers from the 1–42 atlas

## 20 → 41 → 42: an aliquot identity becomes a primitive-order test

Write σ for the full divisor sum and s(n)=σ(n)−n. The [earlier aliquot kernel](https://github.com/eliottcassidy2000/math/blob/a0d56c5607ce0fe302f6ffdbf00736310b995c67/05-knowledge/results/aliquot_20q_balanced_log_zeta_20261209.md) has σ(20)=42 and s(20)=22. Call n≥2 a hinge when p=σ(n)−1 is prime and ord_p(2)=n. Equivalently p is a primitive prime divisor of 2^n−1 and, since p>n, is the prime multiplier for which σ(np)=σ(n)². The equivalence uses multiplicativity for the second test and not for the first.

Set k=(p−1)/n, an integer. Then s(n)=(k−1)n+2. Since s(n)=1 for primes and s(n)≥3 for composites, k≥2. For the least branch k=2 we have σ(n)=2n+2 and p=2n+1. Euler's criterion requires p≡1 or 7 mod 8, so n≡0 or 3 mod 4. In particular an even n in the least branch must have v₂(n)≥2. This rules out the candidate 650 without computing its order: 1301≡5 mod 8.

There is a complete algebraic description when there is only one odd prime factor (repetition allowed). Write n=2^a q^b with q odd prime, a,b≥1 and x=2^{a+1}. The divisor identity rearranges to
```
q^b(x−q) = x+2q−3,
x = q+3(q−1)/(q^b−1).
```
For b≥2 the fraction is strictly between 0 and 1. Therefore b=1 and q=x−3. The candidate modulus is p=x²−3x+1, the norm of x−φ² from Q(√5). This is a literal golden-field relation: φ² and its conjugate have sum 3 and product 1. It rules out a≡1 mod 4 whenever p>5, by reduction mod 5. For a≥2, the candidate prime p is 1 mod 8 and hence 2^n≡1 mod p; its order is exactly n iff the tests at n/2 and n/q are both different from 1 modulo p. Neither primality nor these two tests follows just from the norm.

For any even n in the least branch, the odd part has the shape q^(4j+1)t² with q≡1 mod 4, q∤t: σ(odd part) has valuation exactly one, and an odd prime power with odd exponent b contributes v₂(q+1)+v₂(b+1)−1. This restriction is independent of the one-odd-prime classification.

Exact census for 2≤n≤10⁶: prime σ(n)−1 with n|σ(n)−2 occurs for n=20,464,650,130304, all on k=2. All but 650 meet the order test. In particular 20 is the only hinge in the first 42, not the only hinge anywhere. The shape proof is global in the stated branch; the census does not exclude higher k or extra odd-prime factors beyond the cutoff.

## A mixed CRT sign is exactly a second primitive Fermat orientation

Let F_n=2^(2^n)+1, n≥1. Each odd prime divisor is 1 mod 4 (the evident root of −1 suffices). No F_n is a proper prime power: for an odd exponent b>1, q^b−1=(q−1)(1+…+q^(b−1)) has an odd factor >1, and an even exponent would give a square strictly between two consecutive squares for n≥1. The n=0 case is immediate.

Writing ω for the number of distinct prime factors, the roots of z²=−1 mod F_n form a sign cube of size 2^ω. Modulo global sign there are 2^(ω−1) marked orientations. The map to a primitive unordered square pair is literal: from a root z take a Gaussian gcd of F_n and z+i. At each rational prime q^e|F_n exactly one of the conjugate Gaussian prime powers appears, with exponent e, because z+i and z−i share no odd Gaussian prime. The gcd therefore has norm F_n and primitive coordinates. Conversely an unordered primitive pair specifies the Gaussian allocation up to units and conjugation, hence gives the root modulo global sign. This is the same local-to-global sign issue as the [marked 7–21–63 rails](https://github.com/eliottcassidy2000/math/blob/6a4ae5ca05bd35865282086ccafb6d9a262a083f/research/collatz-7-21-63-square-sum-zsigmondy-chan-pak-ladder.md), but here every mixed sign does come from one integral Gaussian norm. For general background on Gaussian factorization and the two-square method see [Conrad's Gaussian integer notes](https://kconrad.math.uconn.edu/blurbs/ugradnumthy/Zinotes.pdf).

Thus a second **primitive** square orientation exists exactly when F_n is composite. It gives a second primitive Pythagorean triangle with hypotenuse F_n under the usual doubling/angle map. For F₅ the two orientations already follow from
```
65536+i = (25−4i)(2556+409i)
(25+4i)(2556+409i) = 62264+20449i.
```
So the exact geometry is not a count of Platonic solids: to settle all n≥5 one would need to force a new CRT sign class at every rung. The phase and height tests in this atlas are intended to distinguish that missing step from a mere repetition of the number 5.

### Small-height census replay (JavaScript)
```js
const N=10**6, S=new Uint32Array(N+1);
for(let d=1;d<=N;d++)for(let n=d;n<=N;n+=d)S[n]+=d;
let max=0;for(const s of S)max=Math.max(max,s);
const prime=new Uint8Array(max+1).fill(1);
prime[0]=prime[1]=0;
for(let p=2;p*p<=max;p++)if(prime[p])for(let i=p*p;i<=max;i+=p)prime[i]=0;
const pow=(x,n,p)=>{let r=1n,a=BigInt(x),q=BigInt(p);for(;n;n=Math.floor(n/2),a=a*a%q)if(n%2)r=r*a%q;return r};
const witness=[];
for(let n=2;n<=N;n++){const p=S[n]-1;if(!prime[p]||(p-1)%n)continue;
 let t=n, fs=[];for(let d=2;d*d<=t;d++)if(t%d===0){fs.push(d);while(t%d===0)t/=d;}if(t>1)fs.push(t);
 witness.push([n,p,(p-1)/n,pow(2,n,p)===1n&&fs.every(d=>pow(2,n/d,p)!==1n)]);
}
if(JSON.stringify(witness)!=="[[20,41,2,true],[464,929,2,true],[650,1301,2,false],[130304,260609,2,true]]")throw Error("census");
```
