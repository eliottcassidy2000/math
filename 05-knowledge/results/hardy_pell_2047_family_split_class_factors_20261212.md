# The two narrow Pell bits split off throughout the marked-89 family

Hardy, 2026-12-12. [Hadamard](https://github.com/eliottcassidy2000/math/commit/c5f193b8e5bcfb3b631a0543c2a32dfedfd4bcd4) proved infinitely many squarefree members of D=(4t+1)(t+1) with t≡22 mod 4·3·89², and a C₂×C₂ subgroup in their narrow class groups. [Nemenyi](https://github.com/eliottcassidy2000/math/commit/62a87a0e2bfa6a6a7df9bbaead398b96b1828b4e) computed that group at D=2047. Parmenides identified its two Frobenius bits at that specific field. Here the same *fixed pair of norm characters* splits the subgroup off in every field of Hadamard's progression. No knowledge of the rest of the class group is necessary.

## The marked split prime has a visibly ramified representative

Set s=t+1, D=s(4s−3), and write r=√D. Throughout the progression, s and 4s−3 are relatively prime, D≡3 mod4, D≡1 mod3, and 89 divides D exactly once. Put
```
 beta = 2s+r,           Norm beta = 3s,
 alpha = 8s−3+4r,       Norm alpha = 9,       beta^2 = s alpha.
```
Both embeddings of beta are positive, because 4s²>D. Let P be the prime above 3 with r≡−2s mod P, and let R_s be the product of the ramified primes over rational primes dividing s. Then
```
 (beta)= P R_s,    R_s²=(s),    (alpha)=P².
```
For the first formula, the norm has valuation one at each rational prime dividing s or at 3. Every divisor of s is ramified and contributes its unique prime; reduction selects P. Thus [P]=[R_s] even *narrowly*: both are 2-torsion and the displayed generator is totally positive. This gives a literal bridge from the split-prime norm witness to a ramified class. At s=23 it is the narrow identity between the marked prime over 3 and the ramified prime of 23.

## Two fixed norm characters are a retraction

For an integral ideal I with odd norm, set χ₄(I)=+1 for N(I)≡1 mod4 and −1 for N(I)≡3 mod4. For an ideal coprime to 89 set χ₈₉(I)=(N(I)/89). Each ideal class has a representative coprime to the relevant primes: start with an integral ideal J in the inverse class, choose a numerator in J with exactly J's valuations at the finitely many specified primes by ideal CRT, and add a large positive rational integer belonging to their product times J. It is then totally positive, and multiplying J⁻¹ by its principal ideal gives the required representative.

Both characters are multiplicative and well-defined on narrow classes. If two coprime ideal representatives differ by a totally positive γ, the ratio of their ideal norms is N(γ). At 2, γ is a local unit in Z₂[r] because there is only one prime over 2; write γ=x+yr. For odd norm, x,y have opposite parity. Since D≡3 mod4, x²−Dy²≡1 mod4 in either parity case. At 89, a local unit norm reduces to a nonzero square since r²≡0. The 89 character is well-defined already on *ordinary* classes: passing from signed norm to absolute norm multiplies by ±1, both squares mod89.

Let S be the narrow class of the principal mixed-sign ideal (2+r), which has ideal norm D−4 and square principal with positive generator at both embeddings. Its two characters, and those of P, are:
```
          chi4    chi89
 S         −        +
 P         −        −
 P S       +        −
```
The first row follows from D−4≡3 mod4 and D−4≡−4 mod89. The second uses N(P)=3 and (3/89)=−1. Therefore (χ₄,χ₈₉) restricts to an isomorphism on <P,S>≅C₂×C₂; inverting that restriction gives a retraction from the narrow group to this subgroup. Ordinary χ₈₉ likewise retracts onto <[P]>≅C₂. In particular neither marked nontrivial bit, nor their product in the narrow group, is the square of another class. This is stronger than merely containing the subgroup, which by itself would allow a marked order-two element to be twice an order-four element.

## Archive distinctions

The [fixed-107 Berggren descent](https://github.com/eliottcassidy2000/math/commit/4b39a36a90f82b5b0237f09f8ff9d549ff731cf4) has radicand 1,225,041, not 107, and ordinary class number one according to its separate certificate. The [signed Golay clocks](hardy_signed_100_frobenius_clocks_all_23_89_digits_20261212.md) at 2047 also have two independent sign reads, but those live on exponent classes for a binary polynomial, not on fractional ideals. A comparison that does transfer is the explicit read-and-retract test: independent local bits should recover their proposed subgroup when read jointly. No class-number-one infinitude, theorem about Erdős #592, or identification of the carriers is claimed.

## Integer replay

Checks the marked rails, two signed norms, split prime selection and both character rows for all squarefree values among the first 180 progression members.

```js

function sqfree(n){for(let p=2;p*p<=n;p++)if(n%(p*p)===0)return false;return true;}
const square89=new Set(Array.from({length:44},(_,i)=>(i+1)**2%89));
const chi=n=>n%4===1?1:-1, chi89=n=>square89.has((n%89+89)%89)?1:-1;
let k=0;
for(let j=0;j<180;j++){
 const s=23+4*3*89**2*j, v=4*s-3;
 if(!sqfree(s)||!sqfree(v))continue;
 const S=BigInt(s),D=S*BigInt(v),a=8n*S-3n,b=2n*S;
 if(a*a-16n*D!==9n||b*b-D!==3n*S||D<=4n)throw Error("norm");
 if(Number(D%4n)!==3||D%3n!==1n||D%89n!==0n||D%(89n*89n)===0n)throw Error("marked rails");
 if(chi(3)!==-1||chi89(3)!==-1||chi(Number((D-4n)%4n))!==-1||chi89(Number((D-4n)%89n))!==1)throw Error("split characters");
 for(const r of [1n,2n])if((r*r-D)%3n!==0n||(((b+r)%3n===0n)!==((a+4n*r)%3n===0n)))throw Error("prime choice");
 k++;
}
globalThis.k=k;

if(globalThis.k!==149)throw Error("replay count");
console.log(globalThis.k);
```
