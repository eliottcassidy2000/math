# A pinned Dickson reduction for consecutive-prime fold packets

**Open target:** [Conjectures.io, Dickson](https://conjectures.io/problems/dickson-dickson-conjecture), task `fc-v2-dickson-dickson-conjecture-8d0fad8afc24b80bb153877f-formalized`. The pinned challenge calls `Dickson.dickson_conjecture` for a finite family of degree-one integer polynomials satisfying the single-form Bunyakovsky conditions and collective Schinzel condition. This note supplies a local certificate for one equal-slope family, not proof of infinitely many simultaneous prime values, and is not submitted externally.

**Archive input:** the [spacing-six actual prime palindrome](https://github.com/eliottcassidy2000/math/commit/eb8e5984d9b066db0f988163eb272f56dcac9c98) and the [padded wheel construction](https://github.com/eliottcassidy2000/abstract-structures/commit/c7a39c22100d4af493bd9dc70f6b62527c816d56) separate local admissibility from occurrence. Dickson, *if true*, supplies more than simultaneous occurrence here: the guard system makes it consecutive.

## General CRT transfer

Let H={0=h_0<…<h_s} be a finite admissible set of nonnegative offsets, so it omits a residue modulo every prime. For each unwanted integer in [0,h_s], choose a distinct prime >h_s and make the origin congruent to minus that unwanted offset modulo its guard. The retained offsets avoid these guards because they differ from the excluded offset by a nonzero integer of magnitude < guard prime. CRT gives origin r+Mn with M the product of guard primes. For p|M each retained linear form Mn+r+h_i is nonzero mod p identically. For p∤M all origins modulo p remain available as n varies, so the original admissibility test still applies. The forms are primitive (take gcd with M), degree one, and have positive leading coefficient. Dickson would make them simultaneously prime infinitely many times; then for large n every unwanted offset is a composite multiple of its named guard, giving an exact run of consecutive primes. Small guards may share the work whenever their excluded class avoids H.

## Exact instance: eleven odd guards, one retained shape

On the half-offset scale x=(p−origin)/2 the retained set is H_half={0,12,15,21,27,30,42}. Odd origins make all intervening odd offsets on the ordinary scale even and composite. For an odd guard ℓ and half-offset residue a use origin≡−2a mod ℓ. The concrete pairs (ℓ,a) are
```
(3,1), (5,3), (7,4), (11,2), (17,9), (19,17), (23,6),
(43,5), (47,14), (53,20), (59,41).
```
The first seven filters leave just the retained seven sites and the four holes 5,14,20,41. The last four are singleton guards. Coverage is not claimed to be minimal. CRT, including the odd-origin constraint, gives
```
  origin = 93186733752559 + 108451742190330 n.
```
The seven forms have intercepts given by adding 0,24,30,42,54,60,84 to the origin's intercept. For primes dividing the modulus, the checked masks avoid each retained offset. The only primes at most seven are 2,3,5,7, all in the modulus; an unguarded prime >7 cannot be covered by seven sites. Thus admissibility is proved exactly, not from a finite check standing in for larger primes.

This would yield infinitely many physical spacing-six resets under the single seven-form instance of Dickson, always with common drivers (12,9,6,3,3,0). One occurrence was already verified at 1,100,219 outside the progression. Even infinitely many translated occurrences would not anchor the left wall at prime 3. The precise outstanding proof target is simultaneous primality for this family (or for general degree-one families), not another CRT search.

Replay of the guards:
```js
const w=[[3,1],[5,3],[7,4],[11,2],[17,9],[19,17],[23,6],
         [43,5],[47,14],[53,20],[59,41]];
const sites=Array.from({length:43},(_,i)=>i);
for(const k of [7,11]) console.log(sites.filter(i=>w.slice(0,k).every(([p,a])=>(i-a)%p!==0)));
let r=1n,M=2n;
for(const [p,a] of w){
 const P=BigInt(p), h=BigInt(2*a);
 while((r+h)%P!==0n)r+=M;
 M*=P;
}
console.log(String(r),String(M));
```
