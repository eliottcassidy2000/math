# The linear and marked elliptic actions lose their common arc optimum at 81

For the [elliptic Frobenius tournament model](https://github.com/eliottcassidy2000/math/commit/97eab0406bb9f7efd617fe2fdf6fd2dd3aebe9ae), write F(x,y)=(ux,−uy), H(x,y)=(ux+1,−uy), with u²=−107 and u≡1 mod 3. These act on (Z/3^k)². At k=3 a single tournament attains both separate minima (351,13). At k=4 they cannot share an optimum: **if H is kept at its minimum 40 arcs, the exact minimum for F is 1,620**, not its free minimum 1,314. This is the unrestricted tournament model, distinct from [Littlewood's regularity restriction](https://github.com/eliottcassidy2000/math/commit/db2dd6ef30906c863a3cbd9165d593421d7ba99b) and [Shannon's 27-state all-shift minimax](https://github.com/eliottcassidy2000/math/commit/e44a39e13bc30dca6894a1fb0742e6fc7aa381f1).

## Critical pairs and the two clocks

Only vertical antipodes {(x,y),(x,−y)}, y≠0, need disagree. On all other pairs one tournament can be chosen equivariantly under both actions: their generated group acts on x through an odd-order group (translations and multiplication by u), so it cannot swap distinct x-coordinates. If x is identical, an element on y is ±u^j; it can swap distinct y-coordinates only if they are negatives, since u has odd order. Thus no noncritical unordered-pair orbit contains an endpoint swap. Choosing equivariant directions there costs no edits for either action.

Represent ±y by the member whose first nonzero ternary digit is 1, so multiplication by u preserves the representatives. Both F and H reverse the reference direction of every critical pair; a defect means the two associated sign bits are equal. At k≤3, u=1, so F necessarily disagrees on every critical pair. H makes one odd cycle of pair sites per y-representative, and alternating except at one edge per cycle attains both bounds.

At k=4, u=28 mod 81. Use the x-clock coordinate x=q(t)=t+27·binom(t,2) mod 81, the x-coordinate of H^t(0,0). H sends t to t+1 and F sends t to 28t: q(28t)=28q(t) mod 81, since q(t)−t has a factor 27 and 28t≡t mod 3. On the y-representatives there are 13 fixed nonunits and nine 3-cycles of units. Each nonunit gives one H-cycle, and the exact H minimum forces one defect on that 81-cycle. The F-cycles there are points or triples spaced 27 apart. On each triple the signs cannot be monochromatic: of its three odd intervals, two avoid the sole H-defect and have opposite endpoint signs. Hence all 13 nonunit blocks simultaneously attain their F minima.

For a unit 3-cycle write its phase z=0,1,2, and use w=z−t mod 3. Then H sends (t,w) to (t+1,w), while F sends (t,w) to (28t,w+1). There are three H-circles and 81 F-triples. H-optimality forces exactly one defect in each circle. An F-triple then contributes one defect if mixed and three if monochromatic.

## Exact 81-clock certificate

Encode any near-alternating H-circle by sign (t+1[t≥c]+b) mod 2, where c=0,…,80 and b is a complement bit. Simultaneous translation t↦t+3 commutes with both actions, so the first cut can be reduced to 0, 1 or 2. Simultaneous complement fixes its b=0. The remaining two signed cuts are arbitrary, leaving 3·162²=78,732 cases. The minimum number of monochromatic F-triples is **17**, attained at cuts (0,0,28) with zero complement bits. The independent nine unit blocks therefore force 9·2·17=306 extra F-disagreements. Adding the free minimum 1,314 gives 1,620; the displayed cuts and equivariant off-antipode directions attain it.

```js
const n=81, P=2*n;
const S=Array.from({length:P},(_,a)=>Array.from({length:n},(_,t)=>
  (t + +(t>=a%n) + +(a>=n))&1));
const F=t=>28*t%n;
let min=n, witness;
for(let a=0;a<3;a++) for(let b=0;b<P;b++) for(let c=0;c<P;c++){
  let mono=0;
  for(let t=0;t<n;t++)
    mono += +(S[a][t]===S[b][F(t)] && S[a][t]===S[c][F(F(t))]);
  if(mono<min) {min=mono; witness=[a,b,c];}
}
if(min!==17 || witness.join()!=="0,0,28") throw Error("certificate mismatch");
console.log(min,witness,1314+9*2*min);
```

The assertion fixes H at 40, not a complete tradeoff curve or a minimax over F and H. The 81 here is the torsion exponent; the tournament has 6,561 vertices.
