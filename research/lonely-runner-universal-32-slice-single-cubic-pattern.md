# A single strided cubic repairs every 32-phase short-slice obstruction

The [16-phase repair theorem](https://github.com/eliottcassidy2000/math/blob/197f105a98dfadfc19f53230827bb54fc681fd38/research/lonely-runner-kleene-frobenius-slice-repair.md) gives a universal consecutive pattern on short slice H=16. At short slice **H=32**, the universal pattern changes to **(0,1,7)**, with all its cyclic translates. On every larger clock in this regime, the single physical strided pattern (0,D,7D), D=n/32, suffices when added to all degree-two reads. The consecutive pattern (0,D,2D) fails in this general model: at H=32, p=353 and primitive root 6, there are 32 masks where it misses the same root as the singleton. Also (0,1,3) fails at p=97 at the third power of the replay root, so screening just one primitive root is insufficient. This concerns arbitrary antiperiodic signs; it is not a counterexample for physical quarter-band signs.

## Finite reduction and proof

There are 2^16 short masks. Compute the exact odd norm of the first-half sign polynomial by repeated quadratic norm down the dyadic tower. Its power of 2 is always 2^15, by the [integral normalization argument](https://github.com/eliottcassidy2000/math/blob/eb9e80bedfd451296088ce2ffe3105d99b1feb2f/research/lonely-runner-dyadic-cubic-continuation-all-scales.md). The maximum normalized norm is 70,529; the only repeated prime factors occurring in any one norm are 17²,31²,97²,127². At an odd prime in the H=32 regime, any missing primitive short root forces that prime to divide such a norm. The norm prime 17 is not in the H=32 regime (its short field clock stops at 16); every other prime observed has a primitive 32nd root in F_p if p≡1 mod 4, or F_(p²) otherwise. In the latter case use an element squaring to −1 to realize the quadratic extension. Check the singleton and the (0,1,7) cubic at all 16 primitive roots and every short mask. None has a common zero. The previously proved marked Frobenius-slice transfer then certifies the indicated strided pattern for every clock width, using this same short test. At a root already visible to the singleton, nothing extra is needed.

The replay below uses exact integer operations. For the norm, all intermediates are safe as JavaScript integers: the coefficient sup bounds at lengths 16,8,4,2,1 are respectively 1,16,2048,16,777,216 and 562,949,953,421,312, by the rule b≤m a² for length m. For evaluating roots, the largest products and coefficient accumulations are also below 2^53. It skips the inadmissible p=17 regime and checks every root rather than inferring cubic behavior from root conjugacy.

```js
const census=(()=>{
function norm(a){if(a.length===1)return a[0];let m=a.length/2,b=Array(m).fill(0); for(let i=0;i<m;i++)for(let j=0;j<m;j++){let k=i+j;b[k%m]+=(k<m?1:-1)*a[2*i]*a[2*j];k++;b[k%m]-=(k<m?1:-1)*a[2*i+1]*a[2*j+1];}return norm(b);}
let N=new Set, primes=new Map, max=0;
for(let b=0;b<65536;b++){let n=Math.abs(norm(Array.from({length:16},(_,i)=>(b>>i&1)?1:-1))/32768);if(!Number.isSafeInteger(n)||n%2===0)throw Error(n);N.add(n);max=Math.max(max,n);let f=n;for(let p=3;p*p<=f;p+=2)if(f%p===0){let e=0;while(f%p===0){f/=p;e++;}primes.set(p,Math.max(e,primes.get(p)||0));}if(f>1)primes.set(f,Math.max(1,primes.get(f)||0));}
return {max,N:[...N].sort((a,b)=>a-b),primes:[...primes].sort((a,b)=>a[0]-b[0])};
})();
if(census.max!==70529||census.N.length!==74||census.primes.filter(x=>x[1]>1).map(x=>x[0]).join()!=="17,31,97,127")throw Error("norm census");
function scan(p){
const mul=(a,b)=>[(a[0]*b[0]-a[1]*b[1]+p*p)%p,(a[0]*b[1]+a[1]*b[0])%p];
const pow=(x,n)=>{let v=[1,0];while(n){if(n&1)v=mul(v,x);x=mul(x,x);n>>=1;}return v;};
let z;outer:for(let x=0;x<p;x++)for(let y=0;y<(p%4===1?1:p);y++)if(pow([x,y],16).join()===`${p-1},0`){z=[x,y];break outer;}
if(!z)throw Error(p);let c=0,q=0,mask;
for(let root=1;root<32;root+=2){const P=Array.from({length:16},(_,i)=>pow(z,i*root));for(let b=0;b<65536;b++){let x=0,y=0;for(let i=0;i<16;i++){let e=(b>>i&1)?1:-1;x+=e*P[i][0];y+=e*P[i][1];}if(x%p===0&&y%p===0){c++;mask=b;let u=0,v=0;for(let i=0;i<16;i++){const f=j=>((b>>(j%16)&1)?1:-1)*(j<16?1:-1);let e=f(i)*f(i+1)*f(i+7);u+=e*P[i][0];v+=e*P[i][1];}if(u%p===0&&v%p===0)q++;}}
}return [p,z,c,q,mask];}
for(const [p] of census.primes)if(p!==17){
 const [,,n,k]=scan(p);if(!n||k)throw Error("unrepaired prime "+p);
}
function scanConsecutive(p){
const mul=(a,b)=>[(a[0]*b[0]-a[1]*b[1]+p*p)%p,(a[0]*b[1]+a[1]*b[0])%p];
const pow=(x,n)=>{let v=[1,0];while(n){if(n&1)v=mul(v,x);x=mul(x,x);n>>=1;}return v;};
let z;outer:for(let x=0;x<p;x++)for(let y=0;y<(p%4===1?1:p);y++)if(pow([x,y],16).join()===`${p-1},0`){z=[x,y];break outer;}
if(!z)throw Error(p);const P=Array.from({length:16},(_,i)=>pow(z,i));let c=0,q=0,mask;
for(let b=0;b<65536;b++){let x=0,y=0;for(let i=0;i<16;i++){let e=(b>>i&1)?1:-1;x+=e*P[i][0];y+=e*P[i][1];}if(x%p===0&&y%p===0){c++;mask=b;let u=0,v=0;for(let i=0;i<16;i++){const f=j=>((b>>(j%16)&1)?1:-1)*(j<16?1:-1);let e=f(i)*f(i+1)*f(i+2);u+=e*P[i][0];v+=e*P[i][1];}if(u%p===0&&v%p===0)q++;}}
return [p,z,c,q,mask];}
if(scanConsecutive(353)[3]!==32)throw Error("consecutive witness");
```
