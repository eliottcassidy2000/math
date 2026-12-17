# The earliest depth-64 square chord has a sharp 29-step square rival on every class

In the [depth-64 no-111 nondescending corridor](https://github.com/eliottcassidy2000/math/blob/c44d62d6861101b7b82433ade2a8c22fdaba045b/research/collatz-depth64-earliest-chord-five-all-classes-square-rival-exclusion.md), the earliest possible square chord is at step five. On **each** of the 74,130 dyadic cylinders, infinitely many seeds attain a square chord there and a smaller square rival entering through a fresh 29-step path. **No shorter fresh square rival can coexist with that chord in the corridor.** The reverse word, read from the landing, is `00001010101011111111111111101`. This is a finite-corridor theorem, not a descent proof or a statement about every lift of a cylinder.

## Fixed frontier and exhaustive exclusion

The forced prefix 110110110 puts x≡507 mod 512. Write x=507+512u. The step-five landing and chord are respectively (81x+85)/32 and (113x+85)/32. The chord is 1793+1808u: it is 1 mod 8 and its roots modulo 113 are ±18. A fresh inverse word starts with an even inverse because the main incoming edge is odd.

At a reverse node keep one progression u=r+Mt and one affine source z+a t. An odd inverse is allowed on the whole progression, nowhere, or on one child t mod 3. Even inversion is always integral. A strict downslope is kept regardless of its intercept, which is safe for exclusion. For any other slope, the gap between seed and source is nonincreasing, so the first lift above the minimum seed 27,584,393,904,123 tests whether that receipt could ever be smaller on the corridor. No missed lift can improve a discarded gap. At each word, apply every square screen jointly to the same t. Through length 29 the only words surviving all chosen modular tests have lengths 27, 28 and 29. The first two are eliminated below. The replay does not assume whole-cylinder reverse integrality.

```js
const x=507n,D=512n,L=(81n*x+85n)/32n,V=81n*D/32n,C=x+L,B=D+V;
const mod=(a,m)=>(a%m+m)%m;
const mods=[8,16,32,64,128,256,3,9,27,81,243,729,5,25,7,49,11,121,13,169,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127];
const masks=mods.map(p=>new Set(Array.from({length:p},(_,i)=>i*i%p)));
function ok(z,a,r,M){
 return mods.every((p,k)=>{const t=BigInt(p),q=Number(mod(C+B*r,t)),Q=Number(mod(B*M,t)),y=Number(mod(z,t)),Y=Number(mod(a,t)),m=masks[k];for(let i=0;i<p;i++)if(m.has((q+Q*i)%p)&&m.has((y+Y*i)%p))return true;return false;});
}
function test(R){
 let good=[],cnt=Array(R+1).fill(0), first=0;
 function go(z,a,r,M,w){
  const j=w.length;
  const min=27584393904123n,X=x+D*r,S=D*M,t=X>=min?0n:(min-X+S-1n)/S;
  if(j&&(a<S||X+S*t>z+a*t)){cnt[j]++;if(ok(z,a,r,M))good.push([j,w,String(z),String(a),String(r),String(M)]);}
  if(j===R)return;
  go(2n*z,2n*a,r,M,w+"0");
  if(!w)return;
  if(a%3n===0n){if(mod(z,3n)===2n)go((2n*z-1n)/3n,2n*a/3n,r,M,w+"1");}
  else{let i=0n;while(mod(z+a*i,3n)!==2n)i++;go((2n*(z+a*i)-1n)/3n,2n*a,r+M*i,3n*M,w+"1");}
 }
 go(L,V,0n,1n,"");
 return [cnt,good];
}
const [count,good]=test(29);
if(count.slice(0,22).some(Boolean)||good.map(x=>x[0]).join()!=="27,28,29")throw Error(JSON.stringify([count,good]));
console.log(count,good);
```

## The three norm equations

For a retained row put C=1793+1808r, B=1808M. The square conditions are Q²=C+B t and Z²=z+a t. Eliminating t gives (B/g)Z²−(a/g)Q²=(Bz−aC)/g, where g=gcd(a,B). In the length-27 row the right side is −772243631=−449·1719919. Modulo 449 the discriminant (B/g)(a/g) is a nonsquare and both coefficients are units. A solution forces both coordinates divisible by 449 and contradicts the valuation one on the right. An exact Euler-criterion check is `(540475497*134217728)^224 ≡ -1 (mod 449)`.

At length 28, set X=2^14 Q and Y=3^7 Z. The norm is X²−339Y²=2445279757. Multiply by powers of the positive integral unit ε=97970+5321√339 to put the positive real value X+Y√339 in [√(N/ε),√(Nε)). All reduced representatives have |Y|<600000, since ε<2·97970 and |Y|≤√(Nε)/(2√339). Exhaustively checking this finite interval gives only (1979516,±107479). In both unit orbits, Y never vanishes mod 27 (six residues per orbit), so Y cannot be divisible by 3^7.

At length 29 the record is (z,a,r,M)=(8509237929,8589934592,42642325,43046721). The norm is X²−226Y²=15185873998 with X=2^15 Q and Y=3^8 Z. Start from 783352−51459√226, and multiply by ε=451+30√226. On exponents h≡850 mod 16384, X≡32768 mod 65536 and Y is odd. On exponents h≡1889 mod 2187, Y is divisible by 6561. The two phases intersect at h=18449234 mod (16384·2187).

Over that progression, **Q ranges through every odd dyadic residue**. To see this, write ε^(2^s)=a_s+b_s√226. For s≥1, v₂(b_s)=s+1, and v₂(a_s−1)≥s+2 (square once, then use the doubling identities and norm one). These bounds also hold for odd multiples of 2^s. Since Y is odd and v₂(X)=15, multiplication by ε^j with v₂(j)=s≥14 changes X at exact valuation s+2. Dividing by 2^15, and using the exponent step 2^14·2187, gives v₂(ΔQ)=1+v₂(Δ indexed step). Thus (Q−1)/2 is an isometry on the exponent index, hence surjective modulo every power of two.

Fix any of the 74,130 seed residues modulo 2^64. Its chord residue has an odd square root modulo 2^59. Choose Q in that residue on the marked Pell progression. The norm forces Q²≡C modulo 113 and modulo 3^16, since B/g=113·3^16 and a/g is a unit at both odd primes. Consequently x=(32Q²−85)/113 is integral, has the required dyadic address, and obeys x≡507+512r modulo 3^16. Combining with x≡507 mod 512 gives u=r mod M. Substitution gives Z²=z+a t exactly. Increasing the exponent by an arbitrarily large positive multiple of the final modulus preserves every mark and makes t positive. The slope a/(512M) is less than one, so the square rival is then positive and smaller. All intermediate inverse steps are legal by construction, and the first inverse is even, so it is fresh.

## Replay for the reduced representatives and phase checks

```js
const reduced=[];
for(let Y=-600000;Y<=600000;Y++){
  const k=2445279757+339*Y*Y, X=Math.round(Math.sqrt(k));
  if(X*X===k)reduced.push([X,Y]);
}
if(JSON.stringify(reduced)!=="[[1979516,-107479],[1979516,107479]]")throw Error("reduction");
function cycle(D,u,v,X,Y,p,ok){
  let x=X%p,y=(Y%p+p)%p,X0=x,Y0=y,t=0,S=[];
  do { if(ok(x,y))S.push(t);
       [x,y]=[(x*u+D*y*v)%p,(x*v+y*u)%p]; t++;
  }while(x!==X0||y!==Y0);
  return [t,S];
}
for(const Y of [-107479,107479])
  if(cycle(339,97970,5321,1979516,Y,27,(x,y)=>!y)[1].length)throw Error("mod 27");
const a=cycle(226,451,30,783352,-51459,65536,(x,y)=>x===32768);
const b=cycle(226,451,30,783352,-51459,6561,(x,y)=>!y);
if(String(a)!=="16384,850"||String(b)!=="2187,1889")throw Error("CRT");
```
The finite checks use exact safe integers (the largest tested squares lie below 2^53); the reverse scan uses BigInt. The construction keeps the original seed address, the chord root, the source's integrality, and its square simultaneously.


## Dropping the rival's square does not remove the ternary address

No **single** reverse word integral on an entire depth-64 dyadic cylinder can give a smaller rival at step five on every lift, even if the rival needn't be square. Indeed the step-five coefficient has ternary valuation four; if the word is integral on adjacent dyadic lifts, its number o of odd inverses is at most four. The landing is 2 mod 3, so freshness first takes E, giving 1 mod 3, and the next inverse is forced E. With those two even inverses, the slope relative to the seed is at least (81/32)·4·(2/3)^o≥2. Its affine carry cannot make it smaller on arbitrarily large lifts.

The finite bank is stronger: through 21 inverses no ordinary smaller rival is possible. At 22 the first one uses `0000101010111111111111` and requires u=15774 mod 177147. Through 29 inverses the union of **all** admissible contracting words covers exactly 204 of the 3^14 ternary residues of u, for sufficiently large lifts (about 0.0043%). This is a density within each prescribed dyadic cylinder, not a density of all Collatz seeds. The same finite scan shows there are no equal-slope or expanding competitors above the least corridor seed in this range.

In particular u=1 mod 3^14 survives every ordinary reverse test through 29 **even if the seed has a square chord**. The chord 1793+1808u is then 3601 mod 3^14, a square unit because it is 1 mod 3. Choose a root at 3^14, either root at 113, and the appropriate odd dyadic square root for the chosen seed class. CRT gives infinitely many actual square chords on that missed class. This does not rule out longer reverse words or other landing times.

For the exact replay, in the first code block save every word passing the height guard instead of applying `ok`. This gives the ternary residues as the last two fields of the output rows. Deduplicate by (r,M), sort by increasing M, and omit residues contained in any earlier one (the moduli are powers of three). Summing 3^14/M for the retained disjoint cylinders gives 204. No retained class contains 1. Checking `a < 512*M` for every counted row also verifies the strict slope assertion.
