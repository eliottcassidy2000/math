# Terminal residue width in the fixed Erdős–Straus prefix

The [attainable-row asymptotic](https://github.com/eliottcassidy2000/math/blob/319d400bf4be8706c3430c9909439661bbc04080/research/erdos_straus_full_prefix_complete_m4_and_density_20261214.md) counts rows, not the distinct prime progressions opening a given row. This note gives their **exact conditional density at every fixed row**, a uniform collision multiplicity at most two, and an explicit Pell family of nontrivial collisions.

## Replace a primitive ratio by one divisor of Y²

Fix m≥4 and freeze p≡1 modulo mL for L=lcm(mv−1:v<Y). Put D=mY−1 and g=gcd(D,L). By the [exact composite criterion](https://github.com/eliottcassidy2000/math/blob/0191ca1f7f286796a9986468f8137412e187e96d24e26c2cec73/research/erdos_straus_composite_first_type_ii_prefix_compatibility_20261214.md), a witness is a primitive pair (a,c) with ac|Y, a+c≡0 mod g, and p≡−a/c mod D. Define d=Ya/c. At a prime with exponent e in Y, the exponent in d is e plus the exponent from a, or e minus the exponent from c, with only one of those nonzero. Thus (a,c)↔d is a bijection with divisors of Y². Since mY≡1 mod D,
```
p≡−m d (mod D),      d≡−Y (mod g).
```
Every eligible d gives a unit terminal class. Let T be the number of distinct residues represented by eligible d modulo D. Exactly φ(lcm(mL,D))/φ(mL) reduced classes modulo lcm(mL,D) extend the frozen prefix. Each is equally frequent among primes in that fixed prefix, by the prime number theorem in fixed arithmetic progressions. Consequently the exact limiting conditional fraction whose first row is Y is
```
T · φ(mL)/φ(lcm(mL,D)).
```
This uses a fixed Y limit in prime height, not uniformity when Y grows.

## Two injective halves and an exact collision formula

Divisors d≤Y are injective under reduction because D>2Y. The involution d↦Y²/d preserves eligibility, exchanges the two halves off the midpoint, and inverts the programmed prime residue −m d, so the large half is also injective. Thus **no residue has more than two primitive witnesses**. Let S be the eligible divisors strictly below Y and b=1 if the midpoint is eligible, zero otherwise (equivalently g|2). Then
```
T=2|S|+b−#{(d,e)∈S² : de≡Y² mod D}.
```
The displayed pairs are ordered because each pair compares one small divisor to the complementary large divisor of the other. The midpoint never collides. This gives T between |S|+b and 2|S|+b; independently it yields an exact computation from the small-half residues.

For m=4 and prime D=q, the eligible witness count before collisions is τ(Y²), and the conditional denominator is q−1. For D=3q in the prime-cofactor branch, it is the number of divisors d|Y² with d≡2 mod 3, and the denominator is again q−1. In this latter case the eligible count has closed form
```
[ τ(Y²) − Π_(ℓ^e||Y, ℓ≡1 mod3) (2e+1) ] / 2 .
```
Here 3∤Y, and the character contributions at primes 2 mod 3 sum to 1 over their exponent range from zero through the even endpoint 2e. The conditional fraction is Y^(−1+o(1)) on the successful rows in both branches, uniformly as a statement about these exact fixed-row limits: at least one class survives and at most τ(Y²)=Y^o(1) do. This supplements the count of which rows are attainable, without a claim about the unrestricted first-hit tail.

## The shortcut collision and a Pell counterexample

If m|Y, then every d|Y/m satisfying the eligibility check gives a collision d and mYd. These are valid divisors of Y², one in each half, and mY≡1 mod D. They are not all the collisions. At m=4, take
```
Y=132840,   D=531359 prime,
d=6561,     e=537920=d+D .
```
Both divide Y² (indeed Y²=5de), and e≠4Yd. Its inverse collision is (32805,2689600). Exactly 567 primitive witnesses reduce to 525 distinct terminal classes, so the first-hit row has conditional density 525/531358 in its frozen prefix. Of its 42 collisions, 40 are the shortcut and two are not.

This happens on an infinite sequence of **algebraic row collisions**, without asserting infinitely many prime or otherwise attainable terminal moduli in that sequence. For any odd j≥1 write X+y√420=(41+2√420)^j. Here X≡−1 mod 42. Put d=(X+1)/42 and Y=10d+5y. Pell's equation gives Y²=5d(d+4Y−1). Thus d and d+D collide mod D with 1≤d<Y<d+D. At j=1 the collision is the shortcut at Y=20. At j=3 it gives the prime example above. Every subsequent odd iterate is noncanonical because d>1.

As a saturation control, at Y=2^k with k≥1 and D=2^(k+2)−1 prime, 2 has order k+2 mod D and the divisor exponents run from 0 through 2k. Thus τ(Y²)=2k+1 and T=k+2; the relative loss can approach one half along this lane if the primes continue. No infinitude of Mersenne primes is assumed.

## Exact replay

The following uses every allowable prime or 3q row through 250000. It counts 50260 attainable rows, 145326 collision pairs of primitive witnesses, with only two noncanonical ones in that range. It is not a proof that future noncanonical collisions must be exceptional.
```js
const N=250000, spf=new Uint32Array(4*N+1);
for(let i=2;i<spf.length;i++)if(!spf[i])
 for(let j=i;j<spf.length;j+=i)if(!spf[j])spf[j]=i;
let rows=0, coll=0, noncanonical=0;
for(let Y=1;Y<=N;Y++){
 const D=4*Y-1,p=spf[D];
 if(p!==D&&(p!==3||D/3<=3||spf[D/3]!==D/3))continue;
 let z=Y,ds=[1];
 while(z>1){let p=spf[z],e=0;while(z%p===0){z/=p;e++;}
  const a=ds;ds=[];
  for(let e2=0,m=1;e2<=2*e;e2++,m*=p)for(const d of a)ds.push(d*m);}
 const seen=new Map();let any=false;
 for(const d of ds){
  if(p!==D&&d%3!==2)continue;
  any=true;const key=d%D;
  if(seen.has(key)){coll++;const x=seen.get(key);
   if(Math.max(x,d)!==Math.min(x,d)*(D+1))noncanonical++;}
  seen.set(key,d);
 }
 rows+=+any;
}
if(rows!==50260||coll!==145326||noncanonical!==2)throw Error([rows,coll,noncanonical]);
```

## Structural draws

- [Lucas summand graph and fresh-square terminals](https://github.com/eliottcassidy2000/abstract-structures/blob/5dfc170a82df742859fad6e2ecaf8bb3401aa5d5/abstract-concepts/lucas-summand-graph-fresh-square-type-ii.md): retain the actual pair before collapsing to a residue.
- [Pell zeta-scale archive](https://github.com/eliottcassidy2000/math/blob/1ff83ec204397c68edbc6ea9332cb647bbf1aade/05-knowledge/results/pell_zeta_scale_20261011.md): a norm-one orbit repeats a marked arithmetic mechanism at new heights.
- [The prime-packet exact-fiber card](https://github.com/eliottcassidy2000/abstract-structures/blob/e546dc3de779cca8eeff19d2733afa06876309f1/abstract-concepts/exact-valuation-fibers-sharp-prime-packet-price.md): a valuation vector is an exact address, not its projection to the final modulus.
