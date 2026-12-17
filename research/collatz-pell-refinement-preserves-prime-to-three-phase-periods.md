# Shared Pell clock periods are structural across all nonempty marked lengths

In the [56-state join](https://github.com/eliottcassidy2000/math/blob/f2242d1ed7e2d37ada15557bf317cf8150c66a6c/research/collatz-pell-shared-phase-three-prime-cores-and-56-state-join.md), the observed local periods do not need rechecking at every new inverse word. For a fixed seed or subray, the marked step is a base unit raised to a fixed odd stride times a power of 3 (and a fixed factor 32 on the dyadic subrays). New inverse words on those charts change the exponent origin and the power of 3. They also change the readout, but do not change the following period formula.

Let R be the quadratic ring modulo a tested odd prime, g the fixed unit stride with the power of 3 removed, and Z a starting point. The annihilator ideal of Z is unchanged when the origin is shifted by a unit. Hence the orbit length n₀ of multiplication by g is independent of the origin: it is the least h>0 with gʰ−1 in the same annihilator. Changing the stride to g^(3^e) makes the orbit length **n₀/gcd(n₀,3^e)**. This is just the order of a power in the cyclic orbit quotient; it works even for nonunit starting points and ramified rings.

For the reported primes through 97, the union of all observed local periods on both chart types is
```
1,2,4,7,8,11,14,22,29,31,41,49,52,62,74 .
```
All are coprime to 3. Therefore observing any one marked word with period n determines the parent period up to an unobserved 3-primary factor, and observing a word of the smallest *attainable mark precision* pins the maximal period for every weaker-to-stronger continuation of that mark. In particular any stronger ternary refinement preserves the period exactly. The same applies to its translates, since the origin does not affect annihilators. Thus on refinements of the existing marks, the 56-state gluing architecture remains exact beyond the enumerated lengths; only the sets of allowed phases can change. This does *not* assert that every wholly new word must require at least the existing mark precision, that additional primes give the same architecture, or that minimal incompatible subsets remain size three.

There is also an unconditional uniformity once a baseline period has been checked: if a baseline mark has exponent precision e=0, or the unshortened stride is tested once, every later ternary mark inherits the same period whenever it is prime to 3. That gives a very small initial verification in place of repeated period censuses.
## Base check: the parent periods already have no factor three

The unshortened stride has now been tested (e=0) at every prime used in the through-97 analysis. Its period arrays, in increasing prime order, are:

```
[{"7":1,"11":1,"13":1,"17":1,"19":1,"23":11,"29":1,"31":1,"37":1,"41":1,"43":1,"47":1,"53":1,"59":1,"61":31,"67":11,"71":1,"73":1,"79":1,"83":41,"89":1,"97":1},{"7":4,"11":2,"13":7,"17":2,"19":2,"23":8,"29":7,"31":2,"37":4,"41":7,"43":22,"47":4,"53":52,"59":29,"61":62,"67":22,"71":4,"73":74,"79":8,"83":14,"89":1,"97":49}]
```

They exactly equal the marked periods, with no hidden factor of 3. Consequently the 11- and 56-state architectures apply to **every ternary refinement or origin shift**, even a new repair word carrying a shallower ternary mark than the audited words, as long as it stays on the same norm orbit and dyadic subray. It is not necessary to check any new local period on those charts.

Replay: use the constants and helper functions up to (but not including) `function forward` in the [cross-prime phase census](https://github.com/eliottcassidy2000/math/blob/992ec2e253f7ff877ba835202d82d38b9de12957/research/collatz-shared-prefix-82-cross-prime-phase-gluing-13-29.md), omitting the opening IIFE. Append:
```js
const P=[7n,11n,13n,17n,19n,23n,29n,31n,37n,41n,43n,47n,53n,59n,61n,67n,71n,73n,79n,83n,89n,97n];
const wanted=[{"7":1,"11":1,"13":1,"17":1,"19":1,"23":11,"29":1,"31":1,"37":1,"41":1,"43":1,"47":1,"53":1,"59":1,"61":31,"67":11,"71":1,"73":1,"79":1,"83":41,"89":1,"97":1},{"7":4,"11":2,"13":7,"17":2,"19":2,"23":8,"29":7,"31":2,"37":4,"41":7,"43":22,"47":4,"53":52,"59":29,"61":62,"67":22,"71":4,"73":74,"79":8,"83":14,"89":1,"97":49}];
for(const k of [0,1]){
 const r=row(k),ans={};
 for(const p of P){
  if(27875n%p===0n||r.a%p===0n)continue;
  const u=normOne(r.D,p).U,g=power(r.D,u,r.Odd*(k===0?32n:1n),p);
  const z=mul(r.D,r.P,power(r.D,u,r.e,p),p);let v=z,n=0;
  do{v=mul(r.D,v,g,p);if(++n>100)throw Error("order");}while(String(v)!==String(z));
  ans[String(p)]=n;
 }
 if(JSON.stringify(ans)!==JSON.stringify(wanted[k]))throw Error("parent periods");
}
```
