# Opposite frieze shears recover the ordered eighth-wedge address

Let N>1 be odd. Put [x]={x,−x} modulo N, and write W(x,y) for the unordered multiset ([x],[y]). The unknown is the **ordered** address (x,y) modulo simultaneous negation. A named shear S_b sends (x,y) to (x+by,y). Keep W(x,y), the first shear read W(S_a(x,y)) for a unit a, and any further reads W(S_b(x,y)). This extends the [single-unit-shear count](https://github.com/eliottcassidy2000/math/blob/4b35fb1a24e818ce4af62d6039491641bab3766a/research/frieze-wedge-all-unit-shears-crt-order-obstruction.md); the other coefficients b need not be units.

**Exact joint count.** Sum φ(d)/4 over divisors d>1 of N satisfying all of:
1. a²≡4 or −4 mod d, but a≢2 and a≢−2 mod d;
2. for every extra coefficient b, either b≡0 mod d or b≡a mod d.

That is the number of doubletons; all other nonempty fibers are singletons. In particular, using the two directed reads a and −a always suffices, even when each read separately has collisions. Two unit coefficients with a unit difference also suffice. These are address decoders, not factoring algorithms.

## Proof

With an axis, the two possible orderings are distinguished by the first shear since a is a unit. With equal nonzero folded coordinates, the two sign choices give [(1+a)x] and [(1−a)x], distinct because 2 and a are units. When the folded coordinates are distinct and nonzero, the first shear cannot confuse same-order relative signs: [x+ay]=[x−ay] would give 2x=0 or 2ay=0.

Thus a colliding pair can be represented by (x,y) and (y,εx), with ε a sign. The second outputs must include both [x] and [y]. So ay=−2x and aεx=−2y: the other sign option would give ay=0 or aεx=0. The coordinates have the same additive order d, and substitution gives εa²=4 mod d. Also [x]≠[y] is equivalent to a≢±2 mod d. Conversely at each such d, take any x of order d, y=−2x/a, and ε chosen by εa²=4. This realizes the doubleton. Folding x and allowing either endpoint as the first coordinate accounts for the factor four: on folded classes, multiplication by −2/a is an involution without fixed points.

For a further read b, the same colliding addresses give the same report exactly when [x+by]=[x] and [y+bεx]=[y]. The first equality means by=0 or by=−2x, i.e. b≡0 or a mod d. The same two conditions follow from the second equality because x and y have the same order and aεx=−2y. This proves the count. For b=−a neither condition can hold: a and 2 are units. Direct inversion is also cheap: list at most four original address candidates and test both shear reads, using arithmetic polynomial in log N.

## The arithmetic and proof-language distinctions

- **CRT:** N=35,a=12 has six doubletons of full order 35. The read b=7 breaks all six, although at 5 it repeats the first shear and at 7 it repeats the unsheared read. Independent packets get to use *different* excuses; the globally folded packet must use the *same* excuse at every prime power. This is a finite, explicit model of the [projected-core comparison](https://github.com/eliottcassidy2000/translations/blob/main/absolute-shtuka/frobenius-core-projected-packet-to-affine-lift-compatibility.md), not an identification of an arithmetic Frobenius or of the released Lean pivot. In the real trace the test is to locate two named, oppositely oriented maps on the same source address, before projecting away their phase.
- **Frieze to MC3:** the opposite determinant-one maps are literal inverses on the marked board; compare the [October opposite-shear example](https://github.com/eliottcassidy2000/math/blob/4b35fb1a24e818ce4af62d6039491641bab3766a/05-knowledge/results/wedge_descent_168_20261029/THEORY.md). On the cycle-product model the shear conjugates translation by (u,v) to translation by (u+bv,v), so it preserves the unmarked cycle spectrum. Thus recovering the oriented address uses more than semiring cycle counts. This complements the [first-return gcd dictionary](https://github.com/eliottcassidy2000/math/blob/4b35fb1a24e818ce4af62d6039491641bab3766a/research/mc3_eighth_wedge_frieze_completion_factoring_and_ph.md); it does not decide unrestricted MC3 division.
- **Addition, multiplication and PH:** difference of two shear parameters controls whether the same additive excuse survives, while the possible packet orders satisfy a multiplicative quadratic congruence. The apparent alternation “for each unit a there exists a repair b that works for every address pair” has the uniform explicit witness b=−a. This does not transfer to arbitrary PH predicates, nor make the bounded-factor decision easy: the latter has a unique checked full sorted factorization certificate for either answer, but the shears only recover an address already encoded in their input. The [adjacent-idempotent wedge](https://github.com/eliottcassidy2000/math/blob/4b35fb1a24e818ce4af62d6039491641bab3766a/research/wedge_idempotent_frieze_factoring_and_alternation.md) instead requires *finding* a splitting cell. This also exemplifies the distinction in [joint legality](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/joint-switch-legality/README.md) and [the problem index](https://github.com/eliottcassidy2000/each-problem/blob/main/README.md).
- **Gilbreath:** if both magnitudes are below N/2, the ordered output fixes their comparison and absolute difference, so a pair of oriented reads removes exactly the local gate ambiguity. This does not show that consecutive primes supply such reads, or bound an infinite Gilbreath cone.

## Exact replay

The script checked 54,864 coefficient/modulus choices, using all ordered addresses modulo simultaneous sign in each chart. The final triple reports the original N=35 doubletons and the counts after b=7 and b=−12.

```js
console.log((()=>{
const mod=(a,n)=>(a%n+n)%n,gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a), phi=n=>Array.from({length:n},(_,j)=>j).filter(j=>gcd(j,n)===1).length;
const check=(n,a,bs)=>{
 const abs=x=>Math.min(mod(x,n),mod(-x,n)), w=(x,y)=>[abs(x),abs(y)].sort((x,y)=>x-y).join(',');
 const buckets=new Map;
 for(let x=0;x<=(n-1)/2;x++) for(let y=0;y<(x===0?(n+1)/2:n);y++){
  const k=[w(x,y),...[a,...bs].map(b=>w(x+b*y,y))].join(';');
  buckets.set(k,(buckets.get(k)||0)+1);
 }
 let count=0;
 for(let d=3;d<=n;d+=2)if(n%d===0&&(mod(a*a-4,d)===0||mod(a*a+4,d)===0)&&mod(a-2,d)&&mod(a+2,d)&&bs.every(b=>mod(b,d)===0||mod(b-a,d)===0)) count+=phi(d)/4;
 if([...buckets.values()].some(x=>x>2)||[...buckets.values()].filter(x=>x===2).length!==count)throw Error([n,a,bs,count]);
 return count;
};
let cases=0;for(let n=3;n<=39;n+=2)for(let a=1;a<n;a++)if(gcd(a,n)===1){
 for(let b=0;b<n;b++){check(n,a,[b]);cases++;}
 if(check(n,a,[-a]))throw Error('opposite');
}
for(let n=3;n<=25;n+=2)for(let a=1;a<n;a++)if(gcd(a,n)===1)for(let b=0;b<n;b++)for(let c=0;c<n;c++){check(n,a,[b,c]);cases++;}
return {cases,example:[check(35,12,[]),check(35,12,[7]),check(35,12,[-12])]};
})());
```
