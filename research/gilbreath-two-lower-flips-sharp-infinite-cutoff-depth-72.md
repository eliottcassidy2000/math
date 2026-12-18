# Depth 72 is the sharp all-depth cutoff for the two-row-one-flip admissibility model

The [depth-72 construction and exact replay through 133](./gilbreath-two-lower-inverse-flips-admissible-depth-72.md) and [later finite exclusions through 250](./gilbreath-two-lower-flips-depth-250-single-prime-veto.md) suggested a periodic suffix. Here is an all-depth certificate. Retain up to two row-one flips, with arbitrary top signs, in the same positive marked inverse family and the same unscaled drivers. The largest all-prime-admissible depth is **72**. This is a statement about an inverse family, not a proof about actual consecutive primes or arbitrary Gilbreath differences.

## Periodic overapproximation

Use the original five-prime wheel M=15015. Start from the prescribed two right marks at separation 2(2^d+1), testing both. Keep the current actual residue x mod M, the top half-gap h mod M, the persistent lower excess D mod M, and the number b of flips. At exponent e, choose either sign for h'=h±(2^e+D), advance x'=x−2h', and require x' to be a unit mod M. A lower flip changes D to D+2^e only for subsequent moves.

In parallel keep the same h,D mod 17, but keep x relative to the first tested mark, and put each relative residue in a 17-bit mask. A full mask rules out *every* translation mod 17, so reject immediately. No candidate is lost by replacing absolute mod-17 coordinates with relative coordinates. The union of the two memories prices exactly the six named primes; it does not require any nonlinear integer sign check.

Now deliberately ignore positivity and permit a lower flip even on the very last step. Extend exponents to negative integers in this modular model. These are only relaxations. The clock has period 120, since 2^120=1 modulo both M and 17. Therefore the entire indefinitely extended search depends only on d mod 120. All 120 initial phases go extinct at or before step 111; phase 67 is the last to go. The biggest intermediate population is 9,927 states (counted with multiplicity). Thus d−1≥111 admits no labeling even on this relaxed wheel; depths 73 through 111 are already excluded by the linked exact replay through 133. This closes the infinite tail without assuming true integer positivity is periodic.

For an actual increasing prime tape, the only exceptions to the wheel are prime labels at most 17, all at its left end. At depths under discussion there are at most three: all labels must be odd and consecutive half-gaps odd, so small labels alternate mod 4. Any four small labels would have to be (3,5,7,13 or 17) or (3,5,11,13 or 17). The pair of equal half-gaps excludes the first choices and the ending 17 in the second choice. For (3,5,11,13) the final two half-gap changes both have size 2, whereas the penultimate inverse change has exponent 2 and nonnegative excess, so has size at least 4. Thus an actual tape would supply the rightmost d−1−3 unit moves. The periodic bounds then exclude all genuine prime tapes with d>95 even if those exceptions are allowed. This latter claim is only an upper bound, not primality of any retained word.

## Standalone modular certificate

```js
function chase(d,steps=300,check17=true){
const M=15015,p=17, P=120;
const gcd=(a,b)=>b?gcd(b,a%b):a,u=Uint8Array.from({length:M},(_,x)=>gcd(x,M)===1);
let w=[1],v=[1];for(let i=1;i<P;i++){w.push(w.at(-1)*2%M);v.push(v.at(-1)*2%p);}
const clamp=(x,m)=>(x%m+m)%m;
let A=[],H=(w[d]+1)%M,K=(v[d]+1)%p;
for(let x=0;x<M;x++)if(u[x]&&u[(x+2*H)%M])A.push([x,H,0,0,0,K,0,1|(1<<(2*K%p))]);
let sizes=[A.length];
for(let j=1;j<=steps;j++){
 let B=[],e=(d-j+P*(1+Math.floor(j/P)))%P,W=w[e],V=v[e];
 for(let [x,h,D,b,s,k,E,mask] of A)for(let t of [-1,1]){
   let g=clamp(h+t*(W+D),M),y=clamp(x-2*g,M);if(!u[y])continue;
   let l=clamp(k+t*(V+E),p),r=clamp(s-2*l,p),q=mask|1<<r;
   if(check17&&q===131071)continue;
   B.push([y,g,D,b,r,l,E,q]);
   if(b<2)B.push([y,g,(D+W)%M,b+1,r,l,(E+V)%p,q]);
 }
 A=B;sizes.push(A.length);
 if(!A.length || A.length>3e6)break;
}
return {stop:sizes.length-1,tail:sizes.slice(-5),max:Math.max(...sizes)};
}
const A=Array.from({length:120},(_,d)=>chase(d,111));
if(!A.every(r=>r.tail.at(-1)===0))throw Error("nonempty phase");
if(Math.max(...A.map(r=>r.stop))!==111)throw Error("extinction height");
if(A.flatMap((r,d)=>r.stop===111?[d]:[]).join()!=="67")throw Error("last phase");
if(Math.max(...A.map(r=>r.max))!==9927)throw Error("peak census");
const live=[];
for(let d=73;d<=114;d++)if(A[d%120].stop>d-4)live.push(d);
if(live.join()!=="73,74,75,76,77,81,82,83,88,89,95")throw Error("exception-tail audit");
```

The mod-17 register is activated precisely when a new named residue is hit, rather than rebuilding the full larger wheel or carrying all label integers. The proof is a finite-state certificate combined with the original finite positive replay, not an extrapolation from the repeated depth patterns.
