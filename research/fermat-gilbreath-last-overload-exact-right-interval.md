# The last overloaded driver locates the highest Gilbreath append failure

**Exact scalar gluing criterion; finite prime replay, not a proof of Gilbreath.** Fix an old half-gap prefix with leading ones verified. For the next gap, read its old right edge in increasing depth as a nonnegative integer word d=(d_0,…,d_(m−1)). Starting with a new half-gap z, fold it successively by z↦|z−d_i|. An old leading wall value 1 extends to 1 exactly when the resulting normalized apex is 0 or 1.

Set C_i=1+sum_(j≥i)d_j, including C_m=1. Call i overloaded if d_i>C_(i+1). Then:

1. The largest successful z is always C_0.
2. If there is no overloaded driver, the exact successful set is every integer in [0,C_0].
3. Otherwise let l be the **last** overloaded driver. The highest failing z below C_0 is exactly C_0−2C_(l+1)−1. The top successful interval has length 2C_(l+1)+1, independent of the size of the overload and all earlier folds. Earlier folds can add or move holes lower down but cannot alter this highest-hole formula.

These statements distinguish a real gap in the exact admissibility set from slack in a sufficient amplitude cap. In particular a *smaller* incoming gap need not be safer when a driver overloads.

## Proof: pull the aperture backward

At the end the successful set is {0,1}. A fold of driver d pulls any successful suffix set S back to (d+S) union ((d−S) intersect the nonnegative integers). The largest element therefore translates by d. If the suffix is the whole interval [0,L], the preimage has no hole iff d≤L; otherwise its exact top interval is [d−L,d+L] and its highest hole is d−L−1. If the suffix already has a highest hole h≥0, the highest hole in the preimage is d+h: above d the reflected branch cannot supply it (the case h=0 means d maps to the missing 0), and all larger values through the new cap work. Starting at the end therefore makes the last overload the only one visible at the highest hole. Summing the translations proves the formula.

The maximum test uses just a sum; the gap test also needs the **ordered suffix sum**. In the aperture's original coordinate, the same examples test exact magnitude beyond a binary parity or tensor projection. This complements the [earliest single-splice parity envelope](https://github.com/eliottcassidy2000/math/blob/c8b96ea204d3e824793643ea299c44ba3c85126a/research/fermat-gilbreath-exact-single-splice-census-127-and-131.md), which bounds a whole family against a fixed old prefix, and does not follow from [formal three-patch rank](https://github.com/eliottcassidy2000/math/blob/6c65cd2f7f2f206379b5c85726693973cf0b3220/research/heraclitus-gilbreath-three-wall-patches-frobenius-smith.md).

## A third append can make a hole even with unchanged mod 4

Start with the true prime prefix 2,3,5,7,11. Its right-edge drivers for the next half-gap are [2,1,1]. Append the prime 19 (half-gap 4, normalized apex 0), then 29 (half-gap 5, normalized apex 0). The driver tape for the third append is now [5,1,1,0,0]. The largest safe half-gap is 8, but the exact safe set is [2,8] in integer units. The prime 31 gives half-gap 1 and normalized apex 2, hence full wall 3. The alternative 43 gives half-gap 7, normalized apex 0, and full wall 1. Both alternatives agree mod 4. This is a prime-valued **nonconsecutive** witness: the earlier two appends skip primes. It says the two preceding successful appends and fixed parity cannot certify the third.

## Replay on consecutive primes

On the first 16,384 actual gaps beginning at 3, the old driver tape never overloaded (including the initially empty tape). The actual entering half-gap always stayed within C_0, so every prefix tested also has the stronger property that *every* smaller nonnegative hypothetical final half-gap is safe at that append. Earlier gaps and the old leading wall are held fixed; this does not assert arbitrary simultaneous decreases. To prove Gilbreath by this sufficient route one would need a genuine prime inequality enforcing both the no-overload condition and the maximum bound on all prefixes. The small skipped-prime example shows why unary primality cannot supply them.

The scalar formula was independently checked against literal folds in 302,734 cases for driver lengths 0–6 and entries 0–4. Run the following as two JavaScript function bodies:
```js
function info(d){let s=1,last=-1,right=1;for(let i=d.length-1;i>=0;i--){if(last<0&&d[i]>s){last=i;right=s;}s+=d[i];}return {cap:s,last,hole:last<0?-1:s-2*right-1,right};}
function fold(x,d){for(const q of d)x=Math.abs(x-q);return x;}
function emit(x,d){const out=[x];for(const q of d){x=Math.abs(x-q);out.push(x);}return out;}
let cases=0,short=null;
for(let n=0;n<=6;n++)for(let m=0;m<5**n;m++){
 let u=m,d=[];for(let j=0;j<n;j++){d.push(u%5);u=Math.floor(u/5);}
 const z=info(d);let cap=-1,hole=-1;for(let x=0;x<=z.cap+2;x++){const ok=fold(x,d)<=1;if(ok)cap=x;else if(x<=z.cap)hole=x;cases++;}
 if(cap!==z.cap||hole!==z.hole)throw Error(JSON.stringify([d,z,cap,hole]));
}
for(let n=1;n<=11&&!short;n++)for(let m=0;m<2**n&&!short;m++){
 const d=Array.from({length:n},(_,j)=>m>>j&1);
 for(let x=0;x<=info(d).cap&&!short;x++){const a=emit(x,d);for(let y=0;y<=info(a).cap&&!short;y++){
  const b=emit(y,a),z=info(b);if(z.hole>=0)short={d,x,y,a,b,z,bad:fold(z.hole,b),good:fold(z.hole+1,b)};
 }}
}
return {cases,short};
```
For the prime replay use the same info and fold functions:
```js

const Q=1<<14,M=250000,s=new Uint8Array(M),p=[];
for(let i=2;i*i<M;i++)if(!s[i])for(let j=i*i;j<M;j+=i)s[j]=1;
for(let i=3;i<M&&p.length<=Q;i+=2)if(!s[i])p.push(i);
const edge=new Int32Array(Q);let holes=0,below=0,law=[],first=null,greatest=null,realBad=0,by=[],f=0;
for(let j=0;j<Q;j++){
 const d=edge.subarray(0,j), x=(p[j+1]-p[j])/2, z=info(d);
 if(z.last>=0){
  holes++;if(!first)first={j:j+1,p:p[j],next:p[j+1],x,d:[...d],z,bad:fold(z.hole,d)};
  if(!greatest||z.hole>greatest.z.hole)greatest={j:j+1,p:p[j],next:p[j+1],x,z,near:[...d.slice(Math.max(0,z.last-3),z.last+4)]};
  if(x<=z.hole){below++;if(law.length<10)law.push({j:j+1,p:p[j],x,z});}
 }
 let y=x;for(let r=0;r<j;r++){const old=edge[r];edge[r]=y;y=Math.abs(y-old);}
 edge[j]=y;if(y>1)realBad++;
 if(j===4095||j===8191||j===Q-1)by.push({end:j+1,holes,below,greatest,realBad});
}
return {by,first,law};
```
