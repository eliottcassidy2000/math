# Exact Hall test for an intercept-uniform polynomial offset wheel

The [polynomial checkpoint criterion](https://github.com/eliottcassidy2000/math/blob/3ff7b839d2383b3a4d908110fda82de920934e4b/research/gilbreath-polynomial-prime-checkpoint-cubic-permutation-wheel.md) says one fixed offset needs a residue-permuting prime, and using a different permutation prime for every allowed offset always works. [Forced switching on a quadratic rail](https://github.com/eliottcassidy2000/math/blob/0a5119f69600e87d9815ab197a14838e93cb0de8/research/gilbreath-quadratic-checkpoints-forced-switching-two-offsets.md) shows why one must block all allowed offsets at the same checkpoint. The exact intermediate rule uses an unavoidable Hall neighborhood.

Let f∈Z[t], E be a nonempty finite set of allowed offsets, W a finite set of distinct primes, and I_p=f(F_p). The candidate at index j is β+f(j)+e for an arbitrary chosen e∈E. Assume first that E is injective mod every p∈W. The following are equivalent:

1. For every intercept β there is an index j at which every candidate is divisible by some wheel prime (possibly different primes at that same index).
2. For every nonempty U⊆E, at least |U| primes p in W satisfy I_p+U=F_p.

Proof. For a fixed β, join e to p when −β−e lies in I_p. At any index a prime can kill at most one offset, by injectivity. So simultaneously killing all offsets implies a matching saturating E. Conversely choose such a matching and solve its required congruences for j independently at the matched primes, then use CRT. Hall's theorem says ∀U, |N_β(U)|≥|U|. For a given U, the fewest possible neighbors, over β, is exactly the number of primes where I_p+U fills F_p: the other primes each have an intercept residue avoiding every element of U, and one β can realize all those residues by CRT. This proves both directions and returns an explicit avoiding intercept when Hall fails. A satisfying index repeats mod ∏W, bounding the number of successive live checkpoints by ∏W−1, as long as all candidates exceed the wheel primes.

In particular for **two offsets** with difference δ this remains an exact decision without injectivity: either a permutation prime divides δ, or the wheel must contain at least one permutation prime and a *different* prime whose missing-value set J_p=F_p\I_p satisfies δ∉J_p−J_p. For the first case that prime alone can kill both. Otherwise remove all primes p|δ: they are nonpermutation primes, so the adversary can disable each independently for both offsets. The remaining wheel is injective and the Hall conditions reduce to a nonempty inevitable neighbor for each singleton and two for the pair. This proves the criterion, including both extremes where there are zero or at least two useful permutation primes. For larger palettes with collisions, the matching criterion remains sufficient as a way to assign distinct primes but not necessary: a single prime can kill a whole residue class of offsets.

## A nonpermutation prime is indispensable
Take f(j)=j³+3j and E={0,2}. The only permutation prime is 3: at 2 the function is zero, while the cubic test for p>3 rules out all primes other than 3 (its discriminant parameter is −9). At 5 the image is {0,1,4}, and its translate by 2 is {1,2,3}, so the union is all residues. The wheel {3,5} stops every intercept; neither prime alone can do so. At β≡0 mod 15 there is precisely one dead index (j≡10 mod 15), so 14 live consecutive indices really are permitted by this wheel. Across all 15 intercepts the longest live lengths, in residue order, are
`14,8,8,14,5,14,8,8,14,5,14,8,8,14,5`.
The 14 is sharp as a **wheel** cap, not asserted achievable by actual prime values or consecutive primes. This is a new transfer to marked polynomial checkpoint rails, not a proof that a Gilbreath boundary has such a rail.

```js
const primes=[3,5],E=[0,2],f=x=>x*x*x+3*x;
const mod=(x,p)=>(x%p+p)%p;
const I=p=>new Set(Array.from({length:p},(_,j)=>mod(f(j),p)));
for (const U of [[0],[2],E]) {
  const good=primes.filter(p=>new Set([...I(p)].flatMap(x=>U.map(e=>mod(x+e,p)))).size===p);
  if(good.length<U.length)throw Error(U);
}
const lengths=Array.from({length:15},(_,b)=>{
  const live=j=>E.some(e=>primes.every(p=>mod(b+f(j)+e,p)!==0));
  return Math.max(...Array.from({length:15},(_,i)=>{
    let n=0;while(n<15&&live(i+n))n++;return n;
  }));
});
console.log(lengths);
```
