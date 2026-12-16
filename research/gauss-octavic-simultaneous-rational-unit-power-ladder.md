# Exact simultaneous dyadic rational-unit power ladder for even return addresses

Let β∈Q∩2Z₂, W+2/W=β, X+X⁻¹=2/W−2, Y+Y⁻¹=W−2. Use the minimal marked local field as classified in the [even rational splitting note](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c03c7b58e6c7599944f76f15be59fb1f2caeb32f/sources/gauss-octavic-even-rational-dyadic-splitting-units.md). A simultaneous rational-unit 2-power test on the four-vector asks whether it is projectively a vector of 2-power-th powers with separate rational 2-adic unit coefficients. Equivalently the two within-pair ratios and one cross ratio must all belong to `Q₂^unit * E^(2^j)`. In fact the positive assertions below use ratios that are odd rational integers or their reciprocals.

**The largest simultaneous power is exactly 1 if β≡2 mod 4, 2 if β≡4 mod 8, and 4 if β≡0 mod 8.** No extension of the minimal marked field is asserted. The tests are local, not global hyperplane height estimates, and do not include arbitrary ramified coefficients.

## Two short directions
If β≡2 mod4, the local extension has Galois group D4 and exactly three quadratic subfields: Q₂(i), Q₂(√5), and Q₂(√−5). Indeed the return discriminant β²−8 has rational squareclass −1, and the other generator is the unramified class 9−2β≡5 mod8. None has an odd-valuation squareclass. The cross ratio is `−2 * (Y/(W X))²`, so modulo any rational unit it cannot be square: its rational squareclass has odd valuation. This covers β≡2 with no search.

If β≡0 mod4 the field is Q₂(ζ₈), so the cross ratio is square as −2 is square, and the within-pair ratios X⁴ and Y⁴ are squares. If β≡4 mod8 [Euler's fourth-power veto](https://github.com/eliottcassidy2000/absolute-shtuka/blob/6916271fbf0949111bb62cf7d7568f86ebaec9fe/sources/octavic-even-return-cross-pair-fourth-power-veto.md) gives the sharp failure: the cross ratio's best possible rational contact is 6, whereas fourth powers are in ±U₁₀. The near-β=4 transport [also gives this contact](https://github.com/eliottcassidy2000/absolute-shtuka/blob/919d80b3483f1faf5aee77a09079e27ec52d24c2/sources/gauss-octavic-rational-ratio-eighth-power-even-address.md). If β≡0 mod8, the within-pair eighth test is already impossible: X⁴+1=(β−4)(2/W)X² has valuation 10, whereas eighth powers are in U₁₄.

## Positive fourth-power test for every β≡0 mod8
Work in E=Q₂(ζ₈), normalize v(2)=4, and write π=ζ₈−1. The fourth power units modulo U₁₃ are exactly ±1 and ±(1+π³)⁴. To see this, ζ₈ spans U₁/U₃. The quotient U₃/U₄ has order two, represented by 1+π³, and −1 spans U₄/U₅. Finally U₅⁴=U₁₃ by the principal-unit logarithm and exponential. The signs can be included in the rational unit.

Only β mod16 is needed. If β and β₀ agree modulo16, evaluate the β polynomial at a β₀ root V₀. Its valuation is at least 18. The β roots are separated by valuation 6, so one of them agrees with V₀ through valuation 12, and the other agrees with its conjugate to the same precision. The corresponding roots X match to valuation 10 since their separation has valuation 2, and so do Y. All three marked ratios are therefore preserved modulo U₁₃: W/W₀, X/X₀, Y/Y₀ lie in U₁₀ and squares lie in U₁₄. It remains to check β₀=0 and β₀=8.

The following finite check uses integral basis (1,π,π²,π³); π is Eisenstein with equation π⁴+4π³+6π²+4π+2. The valuation of a vector is the minimum of 4 v₂(coefficient_i)+i. Searching W mod π¹⁴ with equation true mod π²⁰ locates exactly both roots to valuation 14, since their separation is 6. Correspondingly X,Y mod π¹¹ with equation mod π¹³ locate both roots to valuation 11, since their separation is 2. Squaring therefore leaves all three target residues well defined, including after division by W² of valuation 4. Odd c mod16 is sufficient for the rational unit. Both cases have a valid c for each target on all eight marked sheets. This is an exhaustive bounded residue computation together with an all-β transport proof, not a search over a bounded set of β.

```js
const f=[2n,4n,6n,4n],one=[1n,0n,0n,0n],zero=[0n,0n,0n,0n],pi=[0n,1n,0n,0n];const scale=(a,k)=>a.map(x=>x*k),add=(a,b)=>a.map((x,i)=>x+b[i]),sub=(a,b)=>add(a,scale(b,-1n));
function mul(a,b){let x=Array(7).fill(0n);for(let i=0;i<4;i++)for(let j=0;j<4;j++)x[i+j]+=a[i]*b[j];
while(x.length>4){const c=x.pop(),i=x.length-4;for(let j=0;j<4;j++)x[i+j]-=c*f[j];}return x;}
function v2(x){if(!x)return Infinity;let k=0;while(x%2n===0n){x/=2n;k++}return k}
const v=a=>Math.min(...a.map((x,i)=>4*v2(x)+i)),sq=a=>mul(a,a),pow4=a=>sq(sq(a));const p=[one];while(p.length<14)p.push(mul(pi,p.at(-1)));
function roots(n,filter){let R=[];for(let j=0;j<1<<n;j++){let x=zero;for(let i=0;i<n;i++)if((j>>i)&1)x=add(x,p[i]);if(filter(x))R.push(x);}return R;}
const B=pow4(add(one,p[3])),S=[one,B],C=[1n,3n,5n,7n,9n,11n,13n,15n];
for(const beta of [0n,8n]){
const W=roots(14,w=>v(add(sub(sq(w),scale(w,beta)),scale(one,2n)))>=20);
const profile=[];
for(const w of W){
 const V=sub(scale(one,beta),w);
 const X=roots(11,x=>v(add(sub(sq(x),mul(sub(V,scale(one,2n)),x)),one))>=13);
 const Y=roots(11,y=>v(add(sub(sq(y),mul(sub(w,scale(one,2n)),y)),one))>=13);
 for(const x of X)for(const y of Y){
 const left=scale(sq(y),-2n),right=mul(sq(w),sq(x));
 const contact=(a,b,D)=>C.flatMap(c=>S.map((d,i)=>[String(c),i,Math.min(D,v(sub(a,mul(scale(b,c),d))))]));
 let j=contact(left,right,17),k=contact(pow4(x),one,13),l=contact(pow4(y),one,13);
 profile.push([j.filter(a=>a[2]===17),k.filter(a=>a[2]===13),l.filter(a=>a[2]===13),Math.max(...j.map(a=>a[2]))]);
 }
}
if(W.length!==2||profile.length!==8||profile.some(r=>r.slice(0,3).some(z=>!z.length)))throw Error(String(beta));
console.log(String(beta),profile.length, 'all pairwise and cross ratios pass');
}
```
