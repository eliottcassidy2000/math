# All polynomial apex reads can miss a prime, but not in a dyadic window

The [quadratic and cubic eta comparisons](https://github.com/eliottcassidy2000/math/blob/31f8dddc2842d08bd82312ff6f3a167df151e3bd/research/gilbreath-eleven-site-cubic-apex-blind-start-formal-separation.md) suggest keeping the full eventual polynomial information in a translated apex. This gives a sharp structural distinction: for a block of **2^k input sites**, the whole polynomial-apex profile determines the entire relative input block. At five sites, **two actual consecutive-prime shapes already collide for every polynomial transform** in the eventual translated model. This is about the relative shapes, not identical readings at the actual differing prime starts.

## One signed measure answers every polynomial apex query

Given a strictly increasing integer block of offsets x₀,…,x_(n−1), start with the point measures δ_(x_i). At each fold subtract the two neighboring measures (right minus left) and choose its sign by the first nonzero power moment, from degree zero upward. A zero measure stays zero. Since the support is contained in n distinct sites, ordinary Vandermonde makes the first n moments (0 through n−1) sufficient to decide this sign whenever it is nonzero. Let μ be the measure at the apex.

For any polynomial f with positive leading coefficient, the eventual apex after transforming the translated input is exactly
```
sum over x of μ({x}) f(P+x)           for all sufficiently large P.
```
Indeed, for any signed measure ν and polynomial f of degree d, the leading nonzero term of the translated polynomial integral is the lowest nonzero moment of ν through d times a positive constant. If all these moments vanish, the polynomial is identically zero. Projection to the first d moments therefore commutes with the absolute-sign rule, even at a tie. Negative leading coefficient is immaterial since all differences are absolute; a constant gives zero for n≥2. In particular equal signed measures are necessary and sufficient for agreement on every polynomial transform. Across any two n-site blocks, at most 2n support sites are involved, so **one polynomial jet of degree 2n−1** detects any difference between their full signed measures. Here a jet means the eventual polynomial's coefficients, not one noisy numerical evaluation.

## Lucas gives the dyadic distinction

Sign choices do not alter coefficients mod 2. The coefficient of δ_(x_i) in μ is therefore congruent to binom(n−1,i) mod 2. If n is a power of two, n−1 has all binary digits equal to 1 and every one of these coefficients is odd. The support of μ is then exactly all the input sites, so it recovers the ordered offsets. This is the same parity carrier as Rule 90, but a statement about support of a signed integer measure, not just a residue image. We do not assert failure at every nondyadic width.

## First possible width for loss, with actual prime shapes

The consecutive-prime blocks and their relative offsets are:
```
13,17,19,23,29   →   0,4,6,10,16
31,37,41,43,47   →   0,6,10,12,16
```
For the first sequence the coefficient vector is (−1,0,4,−4,1); for the second it is (−1,4,−4,0,1). Both give
```
μ=−δ₀+4δ₆−4δ₁₀+δ₁₆.
```
Thus after putting the shapes at the same *formal* starting coordinate P, the eventual apex of **every** polynomial transform agrees. For example the ordinary apex is 0 and the squared apex (scaled as x²−1) is 0 as well; the cubic transform x³−x yields 960. The two actual starts 13 and 31 are different, and the theorem does not say the original uncentered prime blocks have equal numerical echoes.

No collision between distinct normalized shapes occurs at a smaller width. Widths 1,2,4 are dyadic. At width 3 the first differences are monotone signs from increasing inputs, so the signed coefficient vector is ±(1,−2,1), with all sites visible. The five-site example is therefore the first possible loss across strictly increasing shapes. Together with the [eleven-site cubic read](https://github.com/eliottcassidy2000/math/blob/31f8dddc2842d08bd82312ff6f3a167df151e3bd/research/gilbreath-eleven-site-cubic-apex-blind-start-formal-separation.md), this separates a menu where one more degree repairs a collision from a menu where **no polynomial degree** does.

```js
function signed(x){
 const n=x.length,P=x.map(u=>Array.from({length:n},(_,k)=>BigInt(u)**BigInt(k)));
 let V=x.map((_,i)=>Array.from({length:n},(_,j)=>+(i===j)));
 while(V.length>1)V=V.slice(1).map((a,i)=>{
  const w=a.map((u,j)=>u-V[i][j]);
  for(let k=0;k<n;k++){
   const s=w.reduce((t,u,j)=>t+BigInt(u)*P[j][k],0n);
   if(s)return s>0n?w:w.map(v=>-v);
  }
  return w;
 });
 return V[0];
}
const L=[[0,4,6,10,16],[0,6,10,12,16]];
const expect=["-1,0,4,-4,1","-1,4,-4,0,1"];
if(L.some((x,i)=>signed(x).join()!==expect[i]))throw Error("full-profile alias");
```

The [exact eta stable chamber](https://github.com/eliottcassidy2000/abstract-structures/blob/8db723ed8ad4d8d2b9405e89344f423eb083f398/research/gilbreath-eta-translation-stable-chamber-and-two-read-decoder.md) is the positive-line predecessor of this moment representation. The [Rule-90 shared-overlap decoder](https://github.com/eliottcassidy2000/math/blob/aff5aa9b244f40c7801589e3603ec1895d9a6ff3/research/rule90-golay-overlap-parity-sharp-fixed-adaptive-phase-banks.md) is a separate parity test respecting physical port names. The [pooled Frobenius obstruction](https://github.com/eliottcassidy2000/absolute-shtuka/blob/085e6fd6272052bef6bbe5592c25262ff3bb7396/sources/project11-pooled-two-binomial-wings-sharp-collision-criterion.md) is a different example where taking more probes of the same aggregate cannot restore an erased label. This is not a leading-wall result.
