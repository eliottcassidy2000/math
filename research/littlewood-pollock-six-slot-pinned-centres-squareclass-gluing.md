# Six Pollock slots: when one set of three centers works for every local target

The [six-slot local theorem](https://github.com/eliottcassidy2000/math/blob/9fe80880c207f01128f6fdfc8807fa9e1b7139ff/research/fermat-pollock-six-slot-local-classification-and-kuratowski-paid-circle.md) allows the three centers to depend on the target. Here is the exact distinction when the centers are pinned. It is the arithmetic analogue of keeping the named ports in [Kintali's integral drawing preprint](https://hexagonmath.org/2612.03660v1): changing the witness is allowed, moving the ports is not.

For p≥5 let A,B,C∈Z_p have pairwise different residues, and use the six indices A±u,B±v,C±w. The first moment is 2(A+B+C); fixing the second is equivalent to

    u²+v²+w²=q.
    T(u,v,w) = A u² + B v² + C w².

The tetrahedral total is a fixed baseline plus T. Subtracting Aq and dividing by the unit B−A reduces the read to t=v²+r w², with r=(C−A)/(B−A), while q stays fixed.

**Pinned chart law.** For p≥11, any fixed q∈Z_p works for *every* t∈Z_p exactly when both −r and r−1 are nonzero squares mod p. At p=7 the same square tests are necessary; the additional restriction is q mod 7 in {3,5,6}. At p=5 no pinned chart with distinct center residues is universal. The large-prime test depends on the marked order only by an equivalent permutation of the three square ratios.

## Necessity and an exact finite test

Near the t-value of a single active port, subtract its center times q. For the A port this gives t=v²+r w². If −r is nonsquare mod p, any p-divisible value of this anisotropic binary form has even p-adic valuation: divide out the smaller valuation of v,w, and the remaining residue cannot vanish. Thus t=p is impossible. At the C port the analogous binary form has ratio r−1, and a target one p-digit away is impossible if that ratio is nonsquare. The third ratio is their product up to inversion and adds no condition.

The exact finite-field test for *all p-adic targets at fixed q* is that every t mod p admits at least two nonzero offsets. Sufficiency is Hensel: the two corresponding Jacobian columns have determinant a unit, because their centers differ. For necessity, suppose a residue has only singular witnesses. If q≠0 mod p, a singular witness can have only one nonzero offset and its center is uniquely determined by t/q. Choose the exact target p away from that center times the exact q; all other offsets would be divisible by p and could only contribute modulo p² as zero. If q≡0 mod p then every singular witness has all three offsets zero, and a target p away from zero likewise fails. This proves the finite criterion, including when q has positive valuation.

For example, choose p=29, centers 0,1,2, and q=1. Every target is attainable over F₂₉: at exceptional targets use the one-active-port witness with square q, and at the others use the character bound below. But the exact tetrahedral target 31, i.e. baseline 2 plus 29, is impossible for the pinned chart even modulo 29². The form v²+2w² is anisotropic mod 29. A full mod-p support table alone misses this carry obstruction.

## Sufficiency and the split-chart count

In the squared coordinates U,V,W, fixing q,t cuts out an affine line with three nonconstant coordinates. If their roots are distinct, expanding the three quadratic-character indicators and applying [Hasse's genus-one bound](https://geodesic.mathdoc.fr/item/JRAM_1936__175_149968/) gives at least (p−15−2√p)/8 positions where all three are nonzero squares. This is positive for p≥29. If exactly two roots coincide, the corresponding coordinates have a square ratio under the pinned tests. Their one remaining square condition and the other coordinate's condition have distinct roots. The two-character count, after removing zeros, is at least (p−5)/4. If all roots coincide, all coordinate ratios are squares and any suitable nonzero input works. These cases exhaust the lines. The finite replay checks all primes 5 through 23 for the stated low-prime exceptions.

Writing χ for the Legendre symbol, the number of normalized shapes r passing both tests is (p−2−3χ(−1))/4. Expand (1+χ(−r))(1+χ(r−1)) over r≠0,1; each individual sum and the product sum equal −χ(−1). In particular there are split shapes at every p≥7. At p≥11, **one choice of centers per prime, independent of the target and even of Q, is enough**: take the shape (0,1,r) and translate it to match the specified S/2 center sum, using the invertibility of 3. The offsets then realize every read at the chosen q.

## Why a finite common menu of rational charts does not follow

Rational r≠0,1 has at least one negative number among −r and r−1. For any finite menu of fixed rational charts, collect the finitely many discriminants of these negative squareclasses. At every sufficiently large prime p≡−1 modulo a common multiple of their conductors, every one of those negative characters is −1. Dirichlet's theorem supplies infinitely many such primes. Thus the menu contains **no individually universal chart** at those primes. This does not rule out a menu that switches charts depending on the target; the failed p-adic balls can be different. Nor does the locally pinned construction bound positive integral indices or settle Pollock.

## Replay

```js
const mod=(x,p)=>(x%p+p)%p;
let checked=0;
for(const p of [5,7,11,13,17,19,23,29,31,37,41,43]){
 const sq=new Set(Array.from({length:p},(_,x)=>x*x%p));
 const roots=[];
 for(let r=2;r<p;r++) {
  const split=sq.has(mod(-r,p))&&sq.has(r-1);if(split)roots.push(r);
  for(let q=0;q<p;q++){
   const hit=new Set();
   for(const V of sq)for(const W of sq){
    const U=mod(q-V-W,p);
    if(sq.has(U)&&[U,V,W].filter(Boolean).length>=2)hit.add(mod(V+r*W,p));
   }
   const expected=split&&(p>7||p===7&&[3,5,6].includes(q));
   if((hit.size===p)!==expected)throw Error(JSON.stringify({p,r,q,hit:[...hit]}));
   checked++;
  }
 }
 if(roots.length!==(p-2-3*(p%4===1?1:-1))/4)throw Error("shape count");
}
console.log(checked);
```
