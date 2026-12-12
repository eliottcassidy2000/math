# A finite bank of reciprocal-moment denominators can miss prime clocks

For a prime degree p put B_p=2^p−1. An independent bank of such clocks has moments α_j=E[gcd(s,2^k−1)^(-j)], s=∏B_p, with k uniform on its period. [The first-moment erasure construction](https://github.com/eliottcassidy2000/math/commit/e92b4f3771b6091cc6bac5ff4fec19de3f9efd17) shows that the reduced denominator of α_1 need not list all degrees. Here are simultaneous erasures, and the boundary of what they can hide. These are collisions of **denominators**, not of the exact moment values.

1. Any finite bank of **odd prime degrees** can be hidden from the denominators of **both** α_1 and α_2 by adding two auxiliary prime degrees. One auxiliary numerator cannot hide the same prime factor in both moments. For example, the bank {3,17,263} has exactly the same first two reduced denominators as {17,263}.
2. For every fixed K there are arbitrarily large hidden banks for which adding K auxiliary prime degrees erases the entire bank from **all** denominators α_1,…,α_K. The denominator tuple is exactly the same as for the auxiliary clocks alone.
3. Conversely, if ℓ divides B_p, the single moment indexed by J=ℓ(ℓ−1) protects the full ℓ-power from every other prime-degree clock. This is a local adaptive test, not a universal fixed list of moments.

## The local congruence and its lift

The independent local moment is A_(r,j)/B_r^j, where

    A_(r,j)=((r−1)B_r^j+1)/r.

Indeed any nontrivial divisor of B_r has order r, and r is the proportion denominator of the event that all of B_r divides 2^k−1. The numerator is an integer (B_r≡1 mod r) and is coprime to B_r. Also distinct prime degrees have coprime Mersenne moduli.

Fix an old p and prescribe r≡s mod p with s≠0. For a prime ℓ|B_p, the base congruence to erase ℓ is

    r ≡ 1−(2^s−1)^(-j)   (mod ℓ).

We need this residue nonzero to find fresh prime r, and it must not equal one. Both hold if (2^s−1)^j≠1 mod ℓ. This congruence lifts uniquely, with r mod p held fixed, to make A_(r,j) vanish modulo every desired power of ℓ. To see this choose a nonnegative representative r and vary it by p·t·ℓ^b when lifting from b to b+1. Since 2^p≡1 mod ℓ, the change leaves 2^r fixed modulo ℓ^(b+1); this follows by repeated binomial powering. It changes (r−1)B_r^j+1 by p·t·ℓ^b B_r^j modulo ℓ^(b+1), with a unit coefficient after removing ℓ^b. Exactly one t mod ℓ works. Use b through j·v_ℓ(B_p) to erase the whole power in the jth denominator.

For j=1 or j=2, every s in {2,…,p−1} works. The only ways for 2^s−1 to be ±1 mod ℓ would give 2^s=2 or 0; the first forces s=1, and the second is impossible. Consequently the triangular CRT assignment from the first-moment construction works at either exponent separately. In increasing order of p, any residue already imposed mod p by a smaller old clock is neither zero nor one. If it is not imposed, choose s=2. New prime factors of B_p are greater than p, so the lifting does not disturb earlier assignments. This proves existence of a reduced CRT class for each j=1,2, and [Dirichlet's theorem](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec18.pdf) gives infinitely many eligible auxiliary primes.

At a common ℓ, one fresh r distinct from ℓ cannot cancel both moments: their two congruences force B_r≡1 and then r≡0 mod ℓ. The special r=ℓ also cannot do both: writing B_ℓ=1+ℓb, the numerator A_(ℓ,j) is 1−jb modulo ℓ. These two values cannot both be zero. In the singleton example the old 7 is erased by 17 at j=1 and by 263 at j=2.

## Simultaneous construction for an arbitrary finite initial block

For part 2, choose any number of old prime degrees p above 3^K, with no degree dividing any other B_p. Such banks can be made by taking each new degree larger than all the previous B_p; every prime divisor of its own B_p is larger than itself. Impose r≡2 mod each old degree. Every ℓ|B_p then exceeds 3^K, so 3^j−1 is nonzero mod ℓ for each 1≤j≤K. Thus the local lift works for each j with s=2, no triangular assignment needed.

Now choose the erasers r_j in order. In addition to erasing all old factors at moment j, impose r_j≡1 mod each earlier auxiliary B_(r_i). Its numerators at **every** observed moment are then 1 mod every prime dividing those earlier auxiliary moduli. Take r_j larger than all prime factors of the old and earlier-auxiliary numerators at all observed moments. No earlier numerator can cancel a factor of B_(r_j), since those factors are larger than r_j. All these new congruences are compatible and reduced; their moduli are coprime to the old moduli and to the old degree constraints. The same no-cross-cancellation step applies to the arbitrary-bank j=1,2 construction. The final reduced denominator at moment j is therefore exactly (∏_(i=1)^K B_(r_i))^j, with every old factor absent.

Finally, at J=ℓ(ℓ−1), if r differs from p and ℓ then B_r is a unit mod ℓ, so B_r^J≡1 and A_(r,J)≡1 mod ℓ. If r=ℓ, the factor ℓ in J gives B_ℓ^J≡1 mod ℓ², again A_(ℓ,J)≡1 mod ℓ. Hence no other clock hides ℓ at this moment. This explains why growing the list of fixed moments can be defeated by moving to larger old prime factors, but a chosen local moment still exposes a given factor.

## Exact literal example

```js
const B=p=>(1n<<BigInt(p))-1n;
const A=(p,j)=>(BigInt(p-1)*B(p)**BigInt(j)+1n)/BigInt(p);
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
for(const j of [1,2]){
 const D=(B(3)*B(17)*B(263))**BigInt(j);
 const N=A(3,j)*A(17,j)*A(263,j);
 const wanted=(B(17)*B(263))**BigInt(j);
 if(D/gcd(N,D)!==wanted)throw Error("old clock still visible");
 const auxN=A(17,j)*A(263,j);
 if(gcd(auxN,wanted)!==1n)throw Error("auxiliary cancellation");
 console.log(j,"old 7 erased; both auxiliary clocks remain");
}
if(gcd(A(17,42)*A(263,42),7n)!==1n)throw Error("protection fails");
console.log("protected moment 42 keeps the old 7");
```
