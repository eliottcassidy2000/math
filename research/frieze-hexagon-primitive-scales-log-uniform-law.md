# Optimal integral frieze hexagons: the stretch is log-uniform

Use the [sharp arithmetic classification of optimal integral hexagon scales](https://github.com/eliottcassidy2000/math/blob/0928a45e8f71dd74c3a287f0f14338075fa97e7f/research/integer-optimal-hexagon-primitive-scales.md). This note counts bracket profiles, not lattice-coordinate frames and not distinct feasible minimum scales. Choose each profile up to cyclic shift by choosing coprime positive (u,v) with sqrt(3)<u/v≤2. Its primitive minimum bracket is m₀=uv/gcd(u,3); all actual scales are m=k m₀, k≥1.

Put L=log(2/sqrt(3)) and c=9L/(2π²). The number of primitive profiles through scale X is
```
P(X)=c X + O(sqrt(X) log X).
```
Exactly one third are asymptotically at odd m₀. Exactly one half have 3|u. These two attributes are asymptotically independent. More generally restricting stretch to any fixed interval (α,β]⊂(sqrt(3),2] replaces L in the leading term by log(β/α), with the same proportions. Thus the ratio u/v has limiting measure dλ/(L λ), independently of both residue flags. This is a local distribution law for the stretch under scale cutoff, not a statement that the allowed odd integer scales have natural density one third.

**Why the factor of three matters.** In the region uv≤Y, α<u/v≤β, substitute u=λv. Its area is Y log(β/α)/2. Its boundary length is O(sqrt Y) in a fixed wedge. By Möbius inversion the density of coprime lattice pairs is 6/π², and the error in the lattice count is O(sqrt Y log Y): dilate by 1/d in the inversion, count the boundary error O(sqrt Y/d+1), and sum to O(sqrt Y). To impose congruence conditions at 2 and 3, first restrict to residue pairs not both zero at either prime, then run the same inversion with (d,6)=1. Dilation permutes each relevant collection of allowed pairs; the lattice estimates are uniform over the fixed modulus. At 3, among the eight allowable pairs, two have u=0 and six do not. At 2 one of the three allowable pairs has both entries odd. CRT makes the two proportions independent. Terms with 3∤u are counted at Y=X; terms with 3|u are counted at Y=3X. Their effective weights are therefore 3/4 and 3·1/4, exactly equal. Odd m₀ is equivalent to both entries odd, since the divided factor 3 is odd. Multiplying the area and effective density gives the constant above.

**When nonprimitive scales are retained.** Counting each distinct bracket profile at its own actual m, the total through X is
```
A(X)=c X log X+O(X),    A_odd(X)=(c/6) X log X+O(X).
```
Use A(X)=∑_k P(X/k). For odd profiles sum the primitive odd count only over odd k, whose harmonic sum has half the main logarithm. The accumulated errors are O(X) by summing sqrt(X/k) log(2X/k) up to X. The same interval-restricted leading terms apply. So the odd fraction falls from one third to **one sixth** when all dilations are counted separately. The denominator is different; neither fraction concerns the cardinality of the set of admissible scales.

Direct independent enumeration at X=100,000 / 1,000,000 gives P=6,559 / 65,578; odd primitive P=2,185 / 21,857; all scaled profiles 109,281 / 1,243,797; odd scaled profiles 12,156 / 146,790. These finite values are not substituted for the limits (the scaled-profile logarithm converges slowly). A short replay needs only a gcd and a strict check u²>3v²:
```js
function gcd(a,b){while(b)[a,b]=[b,a%b];return a;}
function census(X){
 let P=0,O=0,A=0,B=0;
 for(let v=1;v*v<=2*X;v++)for(let u=v;u<=2*v;u++){
  if(u*u<=3*v*v||gcd(u,v)!==1)continue;
  const m=u*v/gcd(u,3);if(m>X)continue;
  P++;const z=Math.floor(X/m);A+=z;
  if(m%2){O++;B+=Math.ceil(z/2);}
 }
 return [P,O,A,B];
}
if(census(100000).join()!=="6559,2185,109281,12156"||
   census(1000000).join()!=="65578,21857,1243797,146790")throw Error("hex profile census");
```

The cut ratio reaches the same real optimum throughout these families. The new law describes how the marked alternating stretches are weighted by their least integral realization; it supplies no unmarked Mondrian tiling or complexity collapse.
