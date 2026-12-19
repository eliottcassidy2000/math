# Five split-prime transfers force the positive hexagonal boundary

Follow the [49/91 split-prime window](https://github.com/eliottcassidy2000/math/blob/ad5e57ee3333d303d5bb5567c6992a6733f2dfc1/research/pollock-split-prime-hexagonal-positivity-49-91.md) and the [same-height square/hexagon comparison](https://github.com/eliottcassidy2000/math/blob/5e0c0f69352c2c71fe0b9f9968c5fc9d78aac2db/research/riemann-pollock-same-height-square-hex-moore-twins.md).

**Result.** Let a be positive and even. At the exact boundary Q=27a², if p⁵ divides a for any prime p≡1 mod 3, the chart has a positive packet. The exponent is uniformly sharp: a=2·73⁴ has no positive packet in this chart. In the Gaussian comparison at the same normalized horizontal cut, the sharp exponent is eight, not five.

## Hexagonal boundary

The packet is (a+x,a−x,3a+y,3a−y), x≡y mod 2. At Q=x²+3y²=27a², the vertical seed is (0,3a); positivity means |x|<a and |y|<3a. Let u=√−3 and z=(x+yu)/2. Write p=ππ̄ in the Eisenstein integers. The displayed seed contains at least five copies of each factor, so each of z(π/π̄)^j for |j|≤5 is integral. They have exactly the same norm, hence preserve both the sum and the cubic sum of the packet.

Modulo the 60° unit action, place the six points jθ for j=0,…,5, where θ=arg(π/π̄). They are distinct since a power of π/π̄ cannot be a unit, by valuations at π and π̄. A shortest cyclic gap is ≤10° and is congruent to jθ for some 1≤|j|≤5. Thus a nonvertical representative lies within 10° of vertical, giving 0<|x|/a≤√27 sin(10°)<1 and consequently |y|<3a. The strict sine bound follows from sin(π/18)<π/18<1/√27.

At a=2·73⁴, the Eisenstein norm is 27·73⁸. The only variable prime allocation is 73, since 3 is ramified; thus the seed, units, and transfers |j|≤4 exhaust all representatives. Use π=(17+u)/2, with ratio (143+17u)/146. Starting with scaled coordinates (x/a,y/a)=(0,3), the first four transfers have minimum possible horizontal numerators under unit rotation 306, 87516, 13716936, and 1099100016, with denominators 292, 42632, 6224272, and 908743712 respectively. All exceed 1 in ratio. The negative transfers have the same minimum by reflection. The seed and its unit rotations fail one of the strict cuts.

## Gaussian comparison

For the circle x²+y²=a² use 0<|x|/a<1/√27. Given any Gaussian split p with p⁸|a, start at ia and take any pair among j=0,…,8 modulo the 90° units. A shortest gap is ≤10°, giving the cut as above. The prime 1697=41²+4² is a sharp witness: a=1697⁷, the allocations are exhausted by |j|≤7, and the ratio is (1665+328i)/1697. For each positive j≤7 both normalized absolute coordinates exceed 1/√27, so even after rotating by units the cut fails. This is a square-lattice window comparison, not a Gaussian representation of the Pollock packet. The common mechanism is the same shortest-gap test with a different residual angle circle.

## Integer replay of both sharp witnesses

```js
const abs = x => x<0n ? -x : x;
const prime = n => {for(let k=2;k*k<=n;k++)if(n%k===0)return false;return n>=2};
if(!prime(73)||!prime(1697))throw Error("prime witnesses");
let x=0n,y=3n,d=1n;
for(let j=1;j<=4;j++){
  [x,y,d]=[143n*x-51n*y,17n*x+143n*y,146n*d];
  if(x*x+3n*y*y!==27n*d*d)throw Error("hex norm");
  if([2n*x,x-3n*y,x+3n*y].map(abs).some(u=>u<=2n*d))
    throw Error("hex witness");
}
[x,y,d]=[0n,1n,1n];
for(let j=1;j<=7;j++){
  [x,y,d]=[1665n*x-328n*y,328n*x+1665n*y,1697n*d];
  if(x*x+y*y!==d*d)throw Error("square norm");
  if(27n*x*x<=d*d || 27n*y*y<=d*d)throw Error("square witness");
}
```

**Next test.** With several split factors, replace the one-prime difference set by the signed sumset of their transfer angles modulo the units. Its smallest nonzero distance to zero is the exact boundary test, but a cardinality estimate only works for a subset whose pairwise differences fit the available allocation budgets. This gives a concrete finite optimization before attempting a global target-covering claim. Neither boundary theorem proves Pollock.
