# Prime-only collar candidates: exact residue cost is a product, not the height bound

The [bounded arbitrary-integer collar result](https://github.com/eliottcassidy2000/abstract-structures/blob/65c408d36a3c13579f03554dd58916ddc5d9c8d0/concepts/guarded-computation/gilbreath-prime-rooted-collar-exact-modular-budget-corrected.md) says a residue bank may need the entire height bound. But **promise just primality, not consecutiveness**, and the exact answer changes. Fix an odd prime root p and its known collar. The safe positive half-gaps form a finite set (no incoming x>1+sum of the edge heights is safe). Let S be the corresponding set of **prime** endpoints r=p+2x. Without any upper height bound, the least modulus on half-gaps that decides safety among candidates with prime endpoints is
```
Q = product of r over S.
```
In fact the deciding moduli are exactly the multiples of Q. For any fixed bank, replace modulus by its lcm.

**Sufficiency:** assuming primality, the test r | (p+2x) means p+2x actually equals r. Divisibility by one of the safe primes is therefore the exact test.

**Necessity:** if a safe r does not divide the modulus q, then gcd(r,2q)=1. By [Dirichlet's theorem](https://ocw.mit.edu/courses/18-785-number-theory-i-fall-2021/mit18_785f21_lec18.pdf#page=1) there are arbitrarily large primes r+2qk. They are unsafe but their half-gaps are identical modulo q to the safe candidate. Thus each safe r divides q. The argument only needs boundedness of the safe set, not an interval: disconnected collars obey the same product test. Empty S gives Q=1.

## Root 23: exact finite stabilization and a two-read adaptive separation

The genuine collar through 23 has safe half-gaps 1 through 5. The only prime endpoints in these five positions are 29 and 31, giving **Q=899** for the unbounded prime-candidate model. With the bounded promise x≤M, the minimum modulus first reaches 899 at **M=8298**, and never goes down thereafter. In fact the last smaller modulus to fail is 754, when the safe endpoint 31 collides with the substituted prime 16619=31+2·754·11. At M=8297 its least deciding modulus is still 754. The code tests every q<899 and includes the endpoint primality checks by trial division, rather than using an estimate for least primes in progressions.

```js
const prime=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const root=23, safe=[29,31], Q=29*31, first=[];
for(let q=1;q<Q;q++){
 let x=Infinity;
 for(const r of safe){
  // r is prime, so the only non-coprime case is r dividing q.
  if(q%r===0)continue;
  let k=1;while(r+2*q*k<=33||!prime(r+2*q*k))k++;
  x=Math.min(x,(r+2*q*k-root)/2);
 }
 first.push(x);
}
const last=Math.max(...first);
if(last!==8298||first.filter(x=>x===last).length!==1||first[753]!==last||!prime(16619))throw Error("onset replay");
```

An adaptive residue observer need not ever read modulus 899. The safe half-gaps 3 and 4 have opposite parity. Read parity first; then read modulus 29 on the odd branch or 31 on the even branch, and accept exactly its named divisibility test. That uses two reads and largest modulus 31, both optimal if each individual modulus must be at most 31. More generally, along each accepting transcript for r the lcm of that branch must be divisible by r: otherwise the Dirichlet collision follows the exact same choices. Thus every adaptive bank needs some query with modulus at least max S, although it need not put all the safe primes on one path.

The arithmetic promise does real work: all-integer, prime-only, and genuinely-consecutive domains are different. The real next prime 29 is safe at this root. The proof gives no guarantee that the least next prime at another root lies in the corresponding safe set, and does not prove the anchored conjecture.
