# The least eventual period of a universal gap-nine bit is 15, with two necessary exceptions

The [two-exception gap-nine bit](https://github.com/eliottcassidy2000/math/blob/c9d85f131681d2eba5387aa3207f4afbed0947c7/research/hardy-gilbreath-one-bit-nonmonotone-gap-nine-coloring.md) has eventual period 15. This period is **minimal**, and any valid coloring that agrees with a period-15 rule except at finitely many positive integers must have exceptions at **both 12 and 16**. This is true even if both records are required to admit a common start at every wheel prime. The claim is about an eventually periodic fixed bit of the raw half-gap, not a monotone quantizer.

### Why a finite witness bank controls an infinite tail

An anchored family (r,t) below has a common-wheel disagreement pair whose ninth-gap values are fixed r and variable t+23#·k for all sufficiently large k. Replacing t by the variable does not change the four-gram multiset or pinned ends (checked over a two-symbol alphabet of constants and the variable). Modulo the primes through 23 the offset sets do not change, and larger primes have more residues than the combined number of sites. Eventually each intermediate fold is affine, because the sign of any affine difference is constant for all large arguments. Lexicographic signs of (slope, intercept) compute that exact limit; each pair has different eventual first failures. No finite height assumption is needed.

If the eventual period is p, a progression t+23#·k fills the whole residue class t mod gcd(p,23#) at large arguments. So two such families whose progressions overlap modulo p force their two *fixed anchors* to have the same color. But the literal edge (4,10) forces opposite colors. For every p from 1 through 14 the families make 4 and 10 equal via one or more overlaps. The replay checks the full small certificate.

For the exception at 12, the literal edges (6,8) and (6,12) force the same color at 8 and 12. The infinite family (8,27) is eventually opposite to 8 and lies at residue 12 mod 15, so the actual 12 cannot follow the period-15 tail. Similarly (16,61) feeds the tail in the residue of 16 itself and forces an exception there. The previous upper construction attains both lower bounds together.

### Replay

```js
const F=[[8,27,[1,2,4,8,10,8,10,8,27,10,8,10,2],[1,2,4,8,10,8,27,10,8,10,8,10,2]],[8,129,[1,2,4,8,10,8,10,8,129,10,8,10,2],[1,2,4,8,10,8,129,10,8,10,8,10,2]],[8,132,[1,2,4,8,10,8,10,8,132,10,8,10,2],[1,2,4,8,10,8,132,10,8,10,8,10,2]],[8,342,[1,2,4,8,10,8,10,8,342,10,8,10,2],[1,2,4,8,10,8,342,10,8,10,8,10,2]],[8,9,[1,2,4,8,10,8,10,8,9,10,8,10,8],[1,2,4,8,10,8,9,10,8,10,8,10,8]],[10,79,[1,2,4,8,10,8,10,8,79,8,10,8,1],[1,2,4,8,10,8,79,8,10,8,10,8,1]],[8,105,[1,2,4,8,16,2,4,8,105,16,2,4,8],[1,2,4,8,105,16,2,4,8,16,2,4,8]],[2,63,[1,2,4,8,16,2,4,8,63,4,8,16,2],[1,2,4,8,63,4,8,16,2,4,8,16,2]],[2,123,[1,2,4,8,16,2,4,8,123,4,8,16,2],[1,2,4,8,123,4,8,16,2,4,8,16,2]],[4,67,[1,2,4,8,16,2,4,8,67,8,16,2,4],[1,2,4,8,67,8,16,2,4,8,16,2,4]],[16,61,[1,2,4,8,16,2,4,8,61,2,4,8,1],[1,2,4,8,61,2,4,8,16,2,4,8,1]]];
const E=[[4,10,[1,2,4,8,10,8,10,23,4,8,10,23,1],[1,2,4,8,10,23,4,8,10,8,10,23,1]],[6,8,[1,2,4,8,6,6,10,8,6,6,6,10,32],[1,2,4,8,6,6,6,10,8,6,6,10,32]],[6,12,[1,2,4,8,6,12,12,12,6,12,12,6,48],[1,2,4,8,6,12,12,6,12,12,12,6,48]]];
const primes=[2,3,5,7,11,13,17,19,23],M=primes.reduce((s,p)=>s*p,1);
function deck(w){return JSON.stringify([w.slice(0,4),w.slice(-4),w.slice(3).map((_,i)=>w.slice(i,i+4).join()).sort()]);}
function depth(w,t){
 let A=w.map(x=>x===t?[1,0]:[0,x]),d=0;
 while(A.length&&A[0][0]===0&&A[0][1]===1){
  A=A.slice(1).map(([m,b],i)=>{let x=m-A[i][0],y=b-A[i][1];return x<0||x===0&&y<0?[-x,-y]:[x,y];});
  d++;
 }
 return d;
}
function wheel(a,b){for(const p of primes){const S=new Set([0]);for(const w of [a,b]){let z=0;for(const x of w){z=(z+2*x)%p;S.add(z);}}if(S.size===p)return false;}return true;}
const ids=(a,b)=>[a[8],b[8]].sort((x,y)=>x-y).join();
for(const [r,t,a,b] of F){
 const sym=w=>w.map(x=>x===t?'variable':x);
 if(ids(a,b)!==[r,t].sort((x,y)=>x-y).join()||deck(sym(a))!==deck(sym(b))||!wheel(a,b)||depth(a,t)===depth(b,t))throw Error('infinite witness');
}
for(const [r,s,a,b] of E)
 if(ids(a,b)!==[r,s].sort((x,y)=>x-y).join()||deck(a)!==deck(b)||!wheel(a,b)||depth(a)===depth(b))
  throw Error('literal witness');
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let p=1;p<15;p++){
 let g=gcd(p,M),S=new Set([4]);let changed=true;
 while(changed){changed=false;for(const [r,t] of F)if(S.has(r))for(const [s,u] of F)
  if(!S.has(s)&&(t-u)%g===0){S.add(s);changed=true;}}
 if(!S.has(10))throw Error('period '+p);
}
if(!F.some(([r,t])=>r===8&&t===27)||!F.some(([r,t])=>r===16&&t===61)||M%15)throw Error('exceptions');
```
