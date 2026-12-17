# Exact dyadic singleton losses for base clocks through 32

This refines the [all-dyadic projection](https://github.com/eliottcassidy2000/math/blob/1e12bb756bf7a49a6802df123cad4ab5a6ce47fb/research/gauss-lonely-runner-adaptive-cubic-all-dyadic-clocks.md) and the [fixed septenary bank](https://github.com/eliottcassidy2000/math/blob/4c583e40b5a6775c2e0b008c5c601020af07d178/research/ramanujan-lonely-runner-256-cubic-and-septenary-fixed-decimation.md). We classify the singleton at every characteristic whose stable base clock has at most 32 phases, not just characteristics up to a search limit.

For odd p put n0=v2(p−1) for p≡1 mod 4 and n0=1+v2(p+1) for p≡3 mod 4. The base clock is 2^n0, with M=2^(n0−1) sign coefficients. At any clock 2^n≥2^n0 put H=2^(n−n0). If x has order 2^n and y=x^H, the order formula for p modulo powers of two gives [F_p(x):F_p(y)]=H. Thus decimating a long sign mask as Σ_(j<H) x^j F_j(y) gives an exact intersection rule:

* The long zero set is the full pullback under x↦x^H of the intersection of the base zero sets of **all** F_j.
* The maximum fraction of zeros is exactly the base maximum: intersection gives the upper bound, and repeating the same extremal short word in every lane gives equality. Every long frequency fiber has exactly H members.

For smaller clocks, any loss lifts to the base: if the short sign polynomial is G and the expansion factor is H, use (1+X+…+X^(H−1))G(X^H). This still has all sign coefficients and vanishes at all preimages of a short zero. Therefore a loss-free base proves no loss at *any* dyadic clock.

## Complete classification for n0≤5

Base clocks 4 and 8 have no losses at any eligible p. At base 16 only p=17 loses frequencies (exactly one of eight in the worst case). At base 32 exactly 29 characteristics lose frequencies, all in the p≡1 mod 4 branch. Only p=97 loses two of sixteen; the other 28 each lose just one of sixteen. These worst fractions persist at all larger clocks of each characteristic. In particular every p≡3 mod 4 with v2(p+1)≤4 is universally loss-free.

The exact bad base list (p:max lost) is:

17:1, 97:2, 353:1, 673:1, 929:1, 1249:1, 1697:1, 2017:1, 2081:1, 2273:1, 2593:1, 2657:1, 3041:1, 3361:1, 4129:1, 5153:1, 5281:1, 6113:1, 7393:1, 8609:1, 8737:1, 10273:1, 11681:1, 13217:1, 16417:1, 16673:1, 16993:1, 17569:1, 17761:1, 49121:1.

Why the finite check is exhaustive over unbounded primes: the norm of a length-M sign mask is bounded by M^(M/2) by Parseval and arithmetic–geometric mean. Its v2 is exactly M−1, since at a primitive complex root z the all-positive sum is −2/(z−1); z−1 is the uniformizer at 2 and any sign change contributes a multiple of 2. A lost orbit costs at least p^d where d=[F_p(y):F_p] (1 or 2 at the base). Hence only primes satisfying p^d≤M^(M/2)/2^(M−1) can occur. This leaves 383 candidate (M,p) pairs: one at M=8 and 382 at M=16. It includes all primes, not just the small ones. At one primitive root, the sign-sum zero test is a two-half intersection. Primitive-root conjugation by any odd exponent permutes the sign masks up to signs, so checking one root decides whether any bad mask exists. The second replay checks every sign mask on every base frequency for each exceptional p, yielding the exact maxima.

This classifies singleton spectra. It does not produce a uniform fixed cubic bank nor a continuous Lonely Runner proof.

```js
function check(){
 const mod=(x,p)=>(x%p+p)%p,pow=(x,e,p)=>{let y=1;while(e){if(e%2)y=y*x%p;x=x*x%p;e=Math.floor(e/2);}return y;};
 const isPrime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1;};
 const vv=x=>{let s=0;while(x%2===0){x/=2;s++;}return s;};
 const got=[],tested=[];
 for(const M of [2,4,8,16]){
 const B=M**(M/2)/2**(M-1);
 for(let p=3;p<=B;p+=2){
 if(!isPrime(p))continue;const linear=p%4===1;
 const n0=linear?vv(p-1):vv(p+1)+1;
 if(2**(n0-1)!==M||(!linear&&p*p>B))continue;
 let a=1,b=0, cols=[];
 if(linear){
 let g=2;while(pow(g,(p-1)/2,p)!==p-1)g++;
 let t=pow(g,(p-1)/(2*M),p);
 for(let i=0;i<M;i++){cols.push([a,0]);a=a*t%p;}
 }else {
 let ok=false;for(let t=0;t<p;t++){
 if(pow(mod(t*t+4,p),(p-1)/2,p)!==p-1)continue;
 a=1;b=0;cols=[];for(let i=0;i<M;i++){cols.push([a,b]);[a,b]=[b,mod(a+t*b,p)];}
 if(a===p-1&&b===0){ok=true;break;}
 }if(!ok)throw Error("quadratic");
 }
 const half=M>>1, sums=(o)=>{const L=[];for(let u=0;u<(1<<half);u++){let a=0,b=0;for(let j=0;j<half;j++){let s=u>>j&1?1:-1;a+=s*cols[o+j][0];b+=s*cols[o+j][1];}
 L.push(mod(a,p)+p*mod(b,p));}return L;};
 const A=sums(0), V=new Set(A);const B2=sums(half);const hit=B2.findIndex(z=>V.has(mod(-z%p,p)+p*mod(-Math.floor(z/p),p)));
 tested.push([M,p]);if(hit>=0){const z=B2[hit];got.push([M,p,A.indexOf(mod(-z%p,p)+p*mod(-Math.floor(z/p),p))+(hit<<half)]);}
 }}
 return {tested:tested.length,byM:[2,4,8,16].map(M=>tested.filter(x=>x[0]===M).length),got};}

function maxloss(M,p){
 const pow=(x,e)=>{let y=1;while(e){if(e%2)y=y*x%p;x=x*x%p;e=e>>1;}return y;};
 let g=2;while(pow(g,(p-1)/2)!==p-1)g++;
 const t=pow(g,(p-1)/(2*M)), h=t*t%p, U=1<<M, sum=new Uint32Array(U), losses=new Uint8Array(U);
 for(let r=0,y=t;r<M;r++,y=y*h%p){
 const z=[1];for(let j=1;j<M;j++)z.push(z[j-1]*y%p);
 const c=z.reduce((a,b)=>a+b,0)%p;sum[0]=0;
 for(let s=0;s<U;s++){
 if(s){const b=s&-s,i=31-Math.clz32(b);sum[s]=(sum[s^b]+z[i])%p;}
 if((2*sum[s])%p===c)losses[s]++;
 }}
 const max=losses.reduce((a,b)=>Math.max(a,b),0);
 return [p,max,losses.indexOf(max),losses.filter(v=>v===max).length];
}
const R=check();
if(R.tested!==383||R.got.length!==30)throw Error("census");
const maxima=R.got.map(([M,p])=>maxloss(M,p));
if(JSON.stringify(maxima.map(r=>r.slice(0,2)))!== '[[17,1],[97,2],[353,1],[673,1],[929,1],[1249,1],[1697,1],[2017,1],[2081,1],[2273,1],[2593,1],[2657,1],[3041,1],[3361,1],[4129,1],[5153,1],[5281,1],[6113,1],[7393,1],[8609,1],[8737,1],[10273,1],[11681,1],[13217,1],[16417,1],[16673,1],[16993,1],[17569,1],[17761,1],[49121,1]]')throw Error("maxima");
console.log(maxima);
```
