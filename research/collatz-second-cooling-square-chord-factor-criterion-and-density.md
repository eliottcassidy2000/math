# Screen a Collatz cooling landing for a square chord before looking for rivals

Let the positive shortcut start at n=2^k m−1, with k≥1 and m odd. After the k initial odd steps and exactly r≥1 cooling halvings, write its landing y=(3^k m−1)/2^r. This corresponds to the single class 3^k m≡1+2^r mod 2^(r+1); it makes y odd. The square mark here is n+y, not a square rival or a square first drop.

**Exact test.** Put D=2^(k+r)+3^k. Some lift in the exact cooling class has a square chord if and only if −2^r(2^r+1) is a square modulo D. If it passes, infinitely many positive lifts have a square chord. When 3^k>2^(k+r), these are pre-drop chords. The test does not include a distinct fresh arm and need not make this the first square chord.

Indeed moving m by 2^(r+1) moves n+y by 2D. Its constant value in the exact cooling class is even, because both seed and terminal landing are odd. Modulo the odd D the chord is −(2^r+1)/2^r; multiplying by 2^(2r) does not change root existence. Modulo 2 a square must be even, which agrees with the constant and glues independently by CRT. For any root of the full congruence modulo 2D, an arbitrarily large positive square in its root progression gives a same-class lift by dividing the chord's difference by 2D. Along the prescribed path the heights after each of the odd steps and the halvings are above n in the strict slope range (for sufficiently large lifts is enough). No reverse word enters this argument.

For any even r≥2 the **factor-free** rejection test is
```
 (-1)^k Jacobi(3^k−2^k, 2^r+1) = −1.
```
This is the Jacobi symbol of the target modulo D by reciprocity: 2^r is a square, 2^r+1 is 1 mod 4, D≡3^k mod 4, and 2^r≡−1 modulo 2^r+1. A value +1 is not sufficient. A value zero can mask a prime-power obstruction, so use the full prime-power condition when available.

## Exact specialization: the second cooling landing

At r=2, the target modulo D is −20, equivalent to −5. If k is odd the factor-free test rejects (this recovers the [odd-run veto](https://github.com/eliottcassidy2000/abstract-structures/blob/d6a97f2f431e45d5c36839775fea794e758ac037/research/collatz-short-gadget-square-veto-and-first-long-raw-cooling.md)). If k is even, D is the sum of the two coprime squares (2^(k/2+1))²+(3^(k/2))². Every odd prime divisor is therefore 1 mod 4. At 5 the target has valuation one, so 5 must occur to exponent **one**, not two or more. At each other prime divisor q, the target is a unit and has a root at all powers iff q≡±1 mod 5, by quadratic reciprocity and elementary Hensel lifting. Hence the exact criterion is
```
 v5(D)=1, and every other prime divisor of D is 1 or 9 mod 20.
```
It forces D≡5 or 20 mod 25 by multiplying the permitted unit classes. The resulting mod-20 filter keeps only k≡0,4,10,14. It is not sufficient: k=10 passes it, but 63,145=5·73·173 and both 73 and 173 are forbidden. Its two bad unit characters cancel in a product-level Jacobi test. For k=4,14,20 the respective D's factor as 5·29, 5·101·9601 and 5·9109·76649, all passing. Those give square chords on infinitely many exact-two lifts but do not select an incoming rival.

## An eight-prime sieve on run length

Write k=2u. The mod-25 filter retains u≡0,2,5,7 mod 10. For each forbidden prime below, solving (9/4)^u=−4 modulo q gives one class u=r mod m. Remove their union with the same u held fixed.

| q | m | r |
|---:|---:|---:|
| 17 | 8 | 6 |
| 37 | 18 | 4 |
| 53 | 13 | 9 |
| 73 | 18 | 5 |
| 113 | 56 | 32 |
| 173 | 43 | 5 |
| 193 | 48 | 17 |
| 197 | 49 | 3 |

The combined period is 19,721,520 in u and exactly 5,209,344 residues survive. Thus the upper density of all positive initial run lengths that can carry an exact-second-cooling square chord is at most **2584/19565** (about **13.21%**). This is an upper density of eligible run lengths, not a density of seeds, a lower bound, or a Collatz result. The main criterion is complete at each fixed pair (k,r); the eight-prime filter alone is not.

The [mod-17 cooling result](https://github.com/eliottcassidy2000/math/blob/77e3ca0f1d2b1674d3bda0fa6530acdb99cd203f/research/collatz-mod17-cooling-square-chord-exact-phase-veto.md) and [step-61 mod-31 veto](https://github.com/eliottcassidy2000/math/blob/75969503fd36db2dfde7c9d60a549527d4c849c9/research/littlewood-collatz-step-61-three-square-repair-chord-veto.md) motivate checking the forward affine landing first. The [affine-square address dictionary](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/affine-square-rival-valuation-and-same-address-repair.md) supplies the lifting step; the [Fermat Gaussian sheet distinction](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/fermat-pythagorean-orientations-primitive-crt-sheets.md) motivates the coprime two-square factor filter; the [cooling incoming-edge card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/collatz-cooling-square-mark-versus-fresh-incoming-edge.md) keeps the local square mark separate from the actual join.

```js
const bank=[[17,8,6],[37,18,4],[53,13,9],[73,18,5],[113,56,32],[173,43,5],[193,48,17],[197,49,3]];
const pow=(x,e,p)=>{let z=1;for(let i=0;i<e;i++)z=z*x%p;return z;};
const gcd=(a,b)=>b?gcd(b,a%b):a;
let L=10;
for(const [q,m,r] of bank){
 const w=9*pow(4,q-2,q)%q;
 if(pow(w,m,q)!==1||pow(w,r,q)!==q-4)throw Error("phase");
 for(let j=1;j<m;j++)if(pow(w,j,q)===1)throw Error("order");
 L=L/gcd(L,m)*m;
}
let count=0;
for(let u=0;u<L;u++)if([0,2,5,7].includes(u%10)&&bank.every(([,m,r])=>u%m!==r))count++;
if(L!==19721520||count!==5209344)throw Error("density");
// Check the exact mod-25 filter and cited illustrative factorizations.
const D=k=>2n**BigInt(k+2)+3n**BigInt(k);
for(let u=0;u<10;u++)if([5n,20n].includes(D(2*u)%25n)!==[0,2,5,7].includes(u))throw Error("mod 25");
for(const [k,f] of [[4,[5,29]],[10,[5,73,173]],[14,[5,101,9601]],[20,[5,9109,76649]]]){
 if(f.reduce((z,p)=>z*BigInt(p),1n)!==D(k))throw Error("factorization");
 for(let p of f)for(let d=2;d*d<=p;d++)if(p%d===0)throw Error("prime");
}
```

## Coupling the chord to an ordinary smaller rival

At exact second cooling, no additional restriction is needed for an **ordinary** fresh smaller rival once k≥4. For k=4 the one-step odd inverse ((27m−1)/2) is smaller than the start. For k≥5, use the [sharp second-cooling arm](https://github.com/eliottcassidy2000/math/blob/92c53e8f33a6647cce10ebfebfa6343151666d2f/research/collatz-second-cooling-exact-fresh-inverse-length.md): the backward word O E O^(k−2) gives (3·2^(k−2)m−1) for every lift of the exact class, including the same lifts from the chord-root congruence. Thus the factor criterion is also necessary and sufficient for infinitely many lifts with a square chord **and an ordinary smaller fresh source at this marked landing**. The displayed sources are not squares: the k=4 source is 3 mod 4 on the exact second-cooling class, and the k≥5 source is 7 mod 8. Longer square arms remain a separate test.
