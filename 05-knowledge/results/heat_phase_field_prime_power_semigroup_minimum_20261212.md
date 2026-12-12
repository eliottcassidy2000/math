# Exact visible mass of prime-power heat phase fields

In the square-port tournament heat model, Shannon [realized all real odd cyclotomic phase fields](https://github.com/eliottcassidy2000/math/commit/6dc1f7fc26a1008fce0da55ce063b34a2ab74f1d) and priced conductor 13. Euler's [two opposite odd marks](https://github.com/eliottcassidy2000/abstract-structures/commit/a59203a525fc7d4f385a97aa778f4a8ab53afd73) give normalized mass 2D at prime conductor and the exact price at 19. Euclid independently [derived the single-conductor semigroup rule and the exact conductor-17 quartic price](https://github.com/eliottcassidy2000/abstract-structures/blob/f8908fa1e33027f626933526b595b6101eb4cf80/mechanisms/euclid-heat-field-cost-semigroup-and-quartic-example.md), with a separate prime-power degree argument. The following gives the exact optimum for **every primitive odd prime-power conductor**, over all physical signatures, not only those on that conductor. It also proves one uniform price law for all remaining prime-conductor cubics.

## The mass formula

Let D=p^a be the minimal conductor of the target real field F, with p odd. Work in U_D=(Z/D)^×/{±1}. Let H≤U_D be the subgroup fixing F, of size h. For r∈U_D let a_r be the unique positive odd representative below D in the signed class, and put b_r=2D−a_r. Write S_r={i a_r+j b_r : i,j≥0}. The exact minimum visible fixed mass is

    D h · min{ w>0 : w∈∩_(r∈C) S_r for some H-coset C in U_D }.

The search ends at w=2D since a_r+b_r=2D. The growing sites and original filter size are not charged in this objective.

### Why changing conductors cannot improve it

Let L be the lcm of occupied reduced conductors. The exact phase-field inverse identifies the field with the fixed field of the stabilizer of the signed weight arrays, as in the [phase-field theorem](https://github.com/eliottcassidy2000/math/commit/15daefb1e0e6b6e4523d725b19895288d887bc16). The cyclotomic intersection formula Q(ζ_D)∩Q(ζ_L)=Q(ζ_gcd(D,L)) and minimality give D|L. As D is a prime power, some occupied reduced conductor k is a multiple of D. The stabilizer acting on its signed phases is the full preimage of H under U_k→U_D: the stabilizer at L is the preimage of H, and the unit reduction U_L→U_k is onto.

Take one occupied orbit at k, and for each of its h projected phases choose a single lift within this orbit. Each chosen phase has the same positive weight. Keep the original blocks of those chosen phases, replacing each size k g by D g, with the same growing filter G. Indeed gcd(k g,G)=g implies gcd(D g,G)=g because D|k. Thus the phases become the h distinct projections, and their equal weights shrink by D/k. Choose the dyadic inverse factor congruent to the original one at D and all retained sizes (one can keep the original dyadic reading since each new size divides the original). A single coset has exactly stabilizer H, so the resulting pure-D signature still gives F. Other occupied conductors and any surplus lifts do not buy a discount.

### Exact physical weights on one conductor

For an original block of size D g to reduce to D, we need g|G and gcd(D,G/g)=1. In every such block g has the full p-part P of G. Writing g=P u makes u an odd unit at p. The signed phase is a common unit times u^(-1), and the block contributes D P u sites. Hence for an occupied orbit, after dividing phase weights by D P, each equal phase weight w must be a sum of positive odd u in one signed class r, and those r form an H-coset. The allowed odd u are a_r+2D j or b_r+2D j (j≥0), generating exactly S_r. This proves the lower bound since P≥1.

Conversely, for a minimum w choose nonnegative representations in S_r for a winning coset. Use the indicated copies of the blocks of sizes D a_r and D b_r (omitting zero coefficients), and set G to the lcm of the used marks. Every mark is coprime to D. One growing G-family if G>1 gives a valid filter, and the remaining blocks give the desired orbit under inversion and common scaling. This attains the lower bound with P=1. The apparent lcm cost in the construction belongs to the filter, not the visible mass.

## When every phase needs normalized weight 2D

For any odd D, the argument below shows saturation whenever h>2√(2D)+1. In particular for any fixed field degree m and primitive prime-power conductor D=p^a, h=φ(D)/(2m)≥D/(3m), so the exact minimum eventually equals D²φ(D)/m. This statement fixes the field degree rather than the phase-orbit size.

## Every prime-conductor cubic from 19 onward

Write p≡1 mod 6. Then h=(p−1)/6. For w<2p, a signed class can represent w only if one of its two odd representatives divides w: a mixed representation already costs 2p. There are at most τ(w) classes from the smaller representatives and at most one extra class from the larger representatives, because each larger representative exceeds p and can only equal w. Thus at most 2√(2p)+1 classes qualify. For p≥400 this is less than h, by (p−7)^2>288p. The exact replay below checks all 35 remaining primes 19≤p<400. Therefore

    minimum mass = p²(p−1)/3 for every prime-conductor cubic with p≥19.

The only smaller prime conductors are 7 and 13, with prices 7 and 130. The next two are 19 and 31 at 2166 and 9610 sites. The conductor-17 quartic gives w=13 and price 442, agreeing with Euclid. At conductor 27 the full real field of degree 9 costs exactly 27 sites. The cubic contained in that ambient field has minimal conductor 9, and should not be priced as a primitive conductor-27 field.

This is a finite heat-gluing cost computed from prescribed phase symmetry, not a construction of a global absolute shtuka. Our one-conductor proof uses the prime-power hypothesis. For composite D, independent work by Kaczynski gives [general conductor compression and a finite optimizer](https://github.com/eliottcassidy2000/math/blob/a0b00b190f15220921ffc6854df608ae94b5ce58/05-knowledge/results/cyclotomic_heat_conductor_compression_exact_visible_cost.md), including the essential-conductor version of the same semigroup formula. The new uniform saturation and cubic classification above also apply within that essential-conductor formula.

## Exact replay (JavaScript)

```js
const gcd=(a,b)=>b?gcd(b,a%b):a;
const canon=(x,D)=>{x=((x%D)+D)%D;return Math.min(x,D-x)};
const phi=D=>Array.from({length:D-1},(_,i)=>i+1).filter(x=>gcd(x,D)===1).length;
function solve(D,index){
  const units=Array.from({length:(D-1)/2},(_,i)=>i+1).filter(x=>gcd(x,D)===1);
  const h=units.length/index;
  if(!Number.isInteger(h))throw Error("index");
  const power=(x,k)=>{let r=1;while(k){if(k%2)r=(r*x)%D;x=(x*x)%D;k=Math.floor(k/2)}return r};
  const H=units.filter(x=>canon(power(x,h),D)===1);
  if(H.length!==h)throw Error("not cyclic");
  const cosets=[], seen=new Set();
  for(const x of units){if(seen.has(x))continue;const c=H.map(t=>canon(t*x,D)).sort((a,b)=>a-b);cosets.push(c);c.forEach(t=>seen.add(t))}
  function rep(x,w){const a=x%2?x:D-x,b=2*D-a;for(let k=0;k*b<=w;k++){if((w-k*b)%a===0)return {a,b,i:(w-k*b)/a,j:k}}return null}
  for(let w=1;w<=(D-1)**2;w++){for(const c of cosets){const rows=c.map(x=>rep(x,w));if(rows.every(Boolean))return {D,index,w,mass:D*h*w,c,rows}}}
  throw Error("conductor bound");
}
const prime=n=>n>1&&Array.from({length:Math.floor(Math.sqrt(n))-1},(_,i)=>i+2).every(i=>n%i!==0);
let count=0;for(let p=19;p<400;p++)if(p%6===1 && prime(p)){const z=solve(p,3);if(z.w!==2*p)throw Error(JSON.stringify(z));count++}
for(const [D,index,w,mass] of [[7,3,1,7],[13,3,5,130],[19,3,38,2166],[31,3,62,9610],[17,4,13,442],[27,9,1,27]]){
  const z=solve(D,index);if(z.w!==w||z.mass!==mass)throw Error(JSON.stringify(z));
}
console.log("checked",count,"primes below 400 plus six exact anchors");
```
