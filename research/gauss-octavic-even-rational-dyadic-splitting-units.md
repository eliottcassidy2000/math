# The even rational octavic rung: dyadic splitting and global empty support

Builds on [Hadamard's ramification gate](https://github.com/eliottcassidy2000/absolute-shtuka/blob/aaf9db02c65c8ab4f07db00037eec3435a45bfdd/sources/octavic-dyadic-common-exponent-exact-ramification-gate-20261216.md) and the [released common-exponent bound](https://github.com/Deicyde/alpoge-dec14/blob/e4d4ff2f8631c051f6ddfc27bb8e47996bd4ff92/Arithmetic/project-12/src/P/M02276.lean#L294-L305). This is a classification of a marked comparison branch, not an absolute shtuka or an improvement to the generic height slope.

Let β be rational and even in Z₂. Take W+2/W=β, X+X⁻¹=2/W−2, Y+Y⁻¹=W−2, and F=Q(W,X,Y). Put K=Q(W) and
```
u²=1−4/W,   v²=1−2W,   (uv)²=9−2β=:δ.
```
Indeed u=(Y−Y⁻¹)/W and v=(X−X⁻¹)/(2/W) with suitable signs, and F=K(u,v). Neither discriminant vanishes: W=4 or 1/2 gives β=9/2, not dyadically even. The global splitting field F has group V4 if δ is a rational square and D4 of order 8 otherwise. At 2:
- If β≡0 mod 4, every completion is the totally ramified quartic Q₂(ζ₈). Its normalized different exponent is 8. There is one such prime in global degree four, two in global degree eight.
- If β≡2 mod 4, the single completion is a D4 extension of degree eight with e=4, f=2 and different exponent 6. Its inertia is V4, and the maximal unramified subfield is Q₂(√5).

The rational 2-adic discriminant exponents of the number field F are consequently 8 in the quartic case, 16 for β≡0 mod 4 and global degree eight, and 12 for β≡2 mod 4.

## Local calculation
The Eisenstein polynomial W²−βW+2 makes K₂ a ramified quadratic, with W a uniformizer and normalized v(2)=2. For u use z=(u−1)/W. It satisfies the Eisenstein equation
```
z²+(2/W)z+4/W³=0.
```
The derivative 2z+2/W in the quartic E=K₂(u) has normalized valuation 2, so E/K₂ has different exponent 2. The derivative 2W−β has valuation 3 over K₂ if β≡0 mod 4 and 2 otherwise. Transitivity gives absolute different exponents 8 and 6, respectively. These are standard [Eisenstein and different calculations](https://math.mit.edu/classes/18.785/2021fa/LectureNotes11.pdf).

If β≡0 mod 4, δ≡1 mod 8: choose r=√δ in Q₂ and v=r/u. Then (u±v)²=(r±1)²−8. Exactly one of r±1 has valuation 1 and yields squareclass −1 (unit part 7 mod 8); the other has valuation ≥2 and yields class 2 or −2. Hence E=Q₂(i,√2)=Q₂(ζ₈). If β≡2 mod 4, δ≡5 mod 8, so √δ generates the unramified quadratic. As E is totally ramified, F at 2 is its unramified quadratic extension. To identify inertia directly, the sign-changing group over K₂ is C2×C2 and the involution above W↦2/W swaps u with v. The subgroup fixing uv consists of simultaneous sign change, swap, their product, and identity, so is V4.

## Global degree and the unit family
Over Q, K is quadratic by its Eisenstein completion. Both u² and v² are nonsquares in K by the respective ramified local tests. Their product δ is square in K exactly when it is square in Q. For β≡2 this follows already at 2 by ramified/unramified incompatibility. For β≡0, the squareclass defining K has odd 2-adic valuation (β²−8 has valuation 3), unlike δ. This proves the dichotomy. If δ=r² is rational, the W-conjugation lifts to u↔r/u, an involution commuting with simultaneous sign change: V4. If δ is nonsquare, the two independent radicals realize the full sign group, and W-conjugation swaps its generators: D4. Thus no other global or local factors have been suppressed.

For every **even integer β**, W and 2/W are integral and their product is 2. Both are units away from 2. The monic reciprocal equations for X,Y make them algebraic units everywhere. At every dyadic prime of F, v(W)=v(2)/2, so −2/W² is a unit there too. Therefore all four entries (X², X⁻², −2Y²/W², −2Y⁻²/W²) are global units. Their sum is zero by expanding the reciprocal equations. They can be the coefficients with x_i=1 for any common exponent N, so the coefficient support is empty. More generally any algebraic units x_i can be used by setting c_i to the corresponding entry divided by x_i^N. This is an infinite **global** sharpness family for the dyadic d log 2 / 4 contribution of the local gate alone: every dyadic prime is uncharged and has e=4, so Σ f_v=d/4. It does not assert sharpness of the entire height bound or give new uniform arithmetic estimates. The addresses are unbounded and hence avoid any fixed finite exceptional address list after discarding finitely many. Examples β=4 (global quartic), β=8 (global octavic split at 2), β=2 (global octavic single prime at 2).

## Modular replay
This checks the residue changes and local rational squareclasses on 4,112 rational samples. The Eisenstein argument, not the finite replay, proves the assertions for all even-in-Z₂ addresses.
```js
const v2=x=>{x=BigInt(x);if(!x)return Infinity;let t=0;while(x%2n===0n){x/=2n;t++}return t};
const mod=(x,m)=>(x%m+m)%m;
let checked=0;
for(let n=-256n;n<=256n;n+=2n)for(let q=1n;q<=31n;q+=2n){
 const d=9n*q-2n*n,delta=n*n-8n*q*q;
 if(mod(d,8n)!==(n%4n===0n?1n:5n)*mod(q,8n)%8n)throw Error('delta product');
 if(v2(delta)!==(n%4n===0n?3:2))throw Error('W discriminant');
 if(n%4n===0n){
  let roots=0;
  for(let r=1n;r<128n;r+=2n)if(mod(q*r*r-d,128n)===0n){
   roots++;
   const x=(r+1n)**2n-8n,y=(r-1n)**2n-8n;
   const [a,b]=v2(x)===2?[x,y]:[y,x];
   if(v2(a)!==2||mod(a/4n,8n)!==7n||v2(b)!==3||![1n,7n].includes(mod(b/8n,8n)))throw Error('cyclotomic class');
  }if(roots!==4)throw Error('Hensel control');
 }checked++;
}
console.log(checked);
```

[Absolute-shtuka source crosswalk](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c03c7b58e6c7599944f76f15be59fb1f2caeb32f/sources/gauss-octavic-even-rational-dyadic-splitting-units.md).
