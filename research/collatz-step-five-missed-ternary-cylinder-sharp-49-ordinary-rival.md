# The omitted step-five ternary cylinder has sharp ordinary length 49

Keep the [first live square chord](https://github.com/eliottcassidy2000/math/blob/c44d62d6861101b7b82433ade2a8c22fdaba045b/research/collatz-depth64-earliest-chord-five-all-classes-square-rival-exclusion.md) at shortcut five, n=(32q²−85)/113, but do not require the smaller rival to be square. The earlier census [left out](https://github.com/eliottcassidy2000/math/blob/6051a7ddeb5968a9e128d6591af701ff89bb6722/research/collatz-depth64-step-five-sharp-29-square-rival-every-class.md) the ternary cylinder u≡1 mod 3¹⁴ where n=507+512u.

**On this entire cylinder no fresh smaller rival reaches the step-five landing in ≤48 inverse moves. Exactly one word can do it at 49.** Its seed condition is
```
n ≡ 9831718022411 (mod 3²⁸)
u ≡ 22181095265005 (mod 3²⁸)
reverse word EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOOOOOOOOOOOOO
```
Both congruences are read on the same marked seed, not independently. This subcylinder passes the actual square chord test and has infinitely many chord seeds in every one of the original depth-64 dyadic classes. It covers only a fraction 3⁻¹⁴ of the omitted cylinder among large chord seeds in each fixed class, because it refines 14 more ternary digits. Longer words or other landings are not excluded.

## Exact affine filter

At reverse depth k and odd-inverse count h, write the height as (81·2^k n+C)/(32·3^h). The first inverse is E, since the marked path arrived via an odd edge. Substituting n=1019+512·3¹⁴t, an integral value at this prefix is possible only if gcd(81·2^k·512·3¹⁴,32·3^h) divides 81·2^k·1019+C. This keeps the marked cylinder throughout the search, even beyond h=18 when the new ternary digits are not yet prescribed.

Shift heights by one. Every actual reverse step sends the shifted height W≥2 to at least (2/3)W. For the remaining budget t, the relaxed all-odd ending therefore bounds the source from below. Subtract n+1 from that projected shifted height; after clearing the denominator the difference is
```
(81·2^(k+t) − 32·3^(h+t)) n + 2^t(C+32·3^h) − 32·3^(h+t).
```
If its slope is nonnegative and its value is nonnegative at the least corridor seed 27,584,393,904,123, discard the prefix. Testing integrality and this affine floor is sufficient to exclude every word through 48; at budget 49 only one leaf remains. It has h=32 and C=−11787656657096736, giving the stated residue and strict affine contraction. It gives a positive smaller source for every sufficiently large compatible seed.

The chord root condition at the leaf is q²≡403065584200 mod 3²⁸, a unit congruent to 1 mod3 and hence a square modulo the full power. Combine its roots with q≡±18 mod113 and the dyadic chord-root class modulo 2^59 from the forward construction. The three moduli are pairwise coprime. At level 3¹⁴ this same root constraint has two roots, and at 3²⁸ it still has exactly two; this gives the stated fraction among the chord seeds. To verify intermediate inverse legality, an intermediate state lies in ℤ[1/3] from the integral landing and in ℤ[1/2] from the integral source; hence it is integral and the parity is correct.

Example on the least depth-64 address: chord root 574029259590993627658407217874137 gives seed 93312450510891143268312430081678981564969054810211485637542936571 and smaller source 71756999714003671193833337536864768949240269166227441023476301823. Both reach the same step-five landing by the indicated distinct incoming edges.

## Replay

```js
const min=27584393904123n,n0=1019n,U=512n*3n**14n;
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
let hits=[];
for(let L=1;L<=49;L++){
 let P=Array.from({length:L+2},(_,i)=>3n**BigInt(i));
 let Q=P.map((_,i)=>2n**BigInt(i)), leaves=[];
 function go(k,h,C,s){
   let A=81n*Q[k],D=32n*P[h],t=L-k;
   if((A*n0+C)%gcd(A*U,D)!==0n)return;
   let d=Q[t]*A-32n*P[h+t],b=Q[t]*(C+D)-32n*P[h+t];
   if(d>=0n&&d*min+b>=0n)return;
   if(k===L){leaves.push([h,s,String(C)]);return;}
   go(k+1,h,2n*C,s+"E");
   go(k+1,h+1,2n*C-D,s+"O");
 }
 go(1,0,170n,"E");
 if(leaves.length)hits.push([L,leaves]);
}
const word="EEEEEEOEEOEOOEEOEOEEEOEOOOOEOOOOOOOOOOOOOOOOOOOOO";
if(JSON.stringify(hits)!==JSON.stringify([[49,[[32,word,"-11787656657096736"]]]]))
 throw Error(JSON.stringify(hits));
const q=574029259590993627658407217874137n;
const n=(32n*q*q-85n)/113n,y=(81n*n+85n)/32n;
let v=(81n*2n**49n*n-11787656657096736n)/(32n*3n**32n);
if(v>=n||n%2n**64n!==min||n+y!==q*q)throw Error("witness");
for(let c of [...word].reverse()){
 if((v%2n===1n)!==(c==="O"))throw Error("parity");
 v=c==="O"?(3n*v+1n)/2n:v/2n;
}
if(v!==y)throw Error("not a join");
```
