# The exact 3-adic image for the shared five-index Pollock chart with variable norm

Fix the common shifted-index sum h=O−4T. In the unchanged 1:3 quartet plus singleton, put f(h)=(h³−h)/6 and W=(T−f(h))/4. At 3, 4 is invertible; the actual equation simplifies exactly to
```
W = a(N−h²+8ha−19a²),
```
where N=Q/4 is an Eisenstein norm and the singleton is h−8a. This follows from the [corrected variable-norm expansion](https://github.com/eliottcassidy2000/abstract-structures/blob/727b13c5dae4ee95f8fd4009ee05d7a9cfcce9d5/concepts/pollock-local-vs-global/shared-fifth-index-nonzero-norm-local-image.md). We treat all 3-adic a,N with no real height or positivity condition.

**Exact image.** If h is a unit, the full image is W≡0 or h mod 3. If h=3H then every W≡0 mod 3 occurs. For a unit W define ε∈{−1,1} by W≡−ε mod 3, and put
```
F = 6H−ε,          F₀ = ε(−h²+8hε−19).
```
Then:

1. The class W≡F+3ε mod 9 always occurs, with all higher digits.
2. If H≢ε mod 3, the class W≡F mod 9 also occurs with all higher digits.
3. If H≡ε mod 3, the class from item 2 shrinks to the **two** complete classes W≡F₀ or F₀+9ε mod 27.

No other W occurs. The respective fixed-h densities are 2/3 for 3∤h, 7/9 for 9|h, and 20/27 for v₃(h)=1. The joint density in (h,T) is **169/243**. When only (h,T) modulo 3^n is specified, the image counts at n=1,2,3,4 are 9, 63, 513, 4563. For n≥4 the fraction is exactly 169/243, not just asymptotic.

## Norm facts and first two digits

At 3 the norm can be written X²+3Y². Its units are exactly the residues 1 mod 3 (all such units are squares by ordinary Hensel lifting). After dividing by each power of 3 the same unit condition persists: if the norm is divisible by 3 then 3|X, so division by 3 gives Y²+3(X/3)². Conversely multiplication by 3 is realized by exchanging the two coordinates and multiplying one by 3. Thus exactly the nonzero 3^j times units 1 mod 3, plus zero, are allowed.

For unit h, reduce W=a(N−(h−a)²) mod 3. This gives residues 0,h; both lift by using unit a=−h,h respectively and varying the unit norm N. If h=3H and W≡0, use N=1 and a≡0, where the derivative with respect to a is a unit. If W is a unit, reduction forces nonunit N and a≡ε mod 3. Now
```
W ≡ 6H−ε + εN mod 9,
```
and nonunit norms are 0 or 3 mod 9. The class with N≡3 lifts by choosing a=ε and varying N in 3+9ℤ₃. For N≡0 mod 9 and H≢ε mod 3 take N=0 and write a=ε+3j. Then (W−F₀)/9 is a polynomial in j whose linear coefficient is a unit and whose higher coefficients are divisible by 3. This lifts the whole F class.

## The exceptional mod-27 class has no later obstruction

When H≡ε mod 3 and N≡0 mod 9, write a=ε+3j as before. Now W(a,0) is constant mod 27. The residues of N mod 27 are 0 and 9, giving precisely the two stated W residues. The shifted class F₀+9ε lifts by varying the norm in 9+27ℤ₃ at a=ε.

For the unshifted class, use N=0 or 27. The polynomial P(j)=[W(ε+3j,0)−F₀]/27 has reduction
```
−j³ + ε j² + η j mod 3
```
for some η. As a function it is the nondegenerate quadratic εj²+(η−1)j, with two image residues. The unique preimage of its vertex value is a nonsingular preimage for the actual cubic: the cubic derivative differs from that of the reduced quadratic by 1. The other image value has two preimages, at most one singular for the actual cubic. Therefore both image residues lift. Changing N from 0 to 27 shifts the normalized image mod 3 by ε, without changing its derivative mod 3, so the two size-two images together give every normalized target. Every higher digit lifts.

The density statements follow by counting classes and using h valuations of masses 2/3, 1/9, 2/9. For finite pairs, h is known only modulo 3^n; check representatives h, h+3^n, h+2·3^n because f has a denominator of 3 at this prime. At n≥4 all changes in f are zero modulo 27, which is the largest test modulus above, so the proportion stabilizes.

Together with the corrected exact mod-4 image at 2 and full image at p≥5, this gives all local images with variable norm at the fixed 1:3 chart. As in the [zero-norm higher-digit count](https://github.com/eliottcassidy2000/math/blob/3a3b89387baf09f841b9f500eddcc9d7aa6091bc/research/hadamard-pollock-shared-zero-norm-dyadic-ternary-counts.md), the extra shared-sum digit matters at small precision; it does not undo exact restrictions at larger precision. The [corner lift atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/f04278e639fc5e767ab3c395ace5f3cde3eb8132/concepts/pollock-local-vs-global/linear-corner-fence-split-prime-lifts.md) suggests separating the ramified valuation from its unit digit. Here the last cubic's formal derivative must be kept separate from the derivative of its induced finite-field function. None of these local statements supplies an integer-height representation.

```js

const mod=(a,m)=>((a%m)+m)%m;
function eligible(h,W){
 const q=mod(W,3);
 if(mod(h,3))return q===0||q===mod(h,3);
 if(q===0)return true;
 const e=q===1?-1:1,H=h/3;
 const F=6*H-e,F0=e*(-h*h+8*h*e-19);
 if(mod(W-F-3*e,9)===0)return true;
 if(mod(W-F,9)!==0)return false;
 return mod(H-e,3)!==0||mod(W-F0,27)===0||mod(W-F0-9*e,27)===0;
}
const q=243,norm=new Set();
for(let x=0;x<q;x++)for(let y=0;y<q;y++)norm.add((x*x+3*y*y)%q);
const hist={};
for(let h=0;h<27;h++){
 const gotten=new Set();
 for(let a=0;a<q;a++)for(const N of norm)gotten.add(mod(a*(N-h*h+8*h*a-19*a*a),q));
 for(let W=0;W<q;W++)if(gotten.has(W)!==eligible(h,W))throw Error([h,W]);
 hist[gotten.size]=(hist[gotten.size]||0)+1;
}
if(JSON.stringify(hist)!=='{"162":18,"180":6,"189":3}')throw Error("histogram");
function pair(n){
 const m=3**n;let count=0;
 for(let h=0;h<m;h++)for(let t=0;t<m;t++){
  let yes=false;
  for(let j=0;j<3;j++){
   const z=h+j*m,f=(z**3-z)/6;
   if(eligible(z,mod(t-f,m)*((m%4===1)?(3*m+1)/4:(m+1)/4)))yes=true;
  }
  count+=yes;
 }
 return count;
}
if(String([1,2,3,4].map(pair))!=="9,63,513,4563")throw Error("paired counts");

```
