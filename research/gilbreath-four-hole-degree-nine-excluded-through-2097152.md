# Four-hole cancellation through degree nine is impossible through width 2²¹

The [exact degree-eight onset](https://github.com/eliottcassidy2000/math/blob/f8736bc27803322ec083e7a79225940966aab380/research/gilbreath-four-hole-octic-exact-onset-1048576.md) is 2²⁰. Extending the jet by one more grade shows a genuine plateau: no four-hole shape can cancel degree nine at that width or the next dyadic width, 2²¹. The **next possible dyadic width is at least 2²²**. The original two onset shapes fail degree nine at **every** dyadic width in the frozen model.

## Sixth Newton coefficient

Retain coefficients through degree six in X−1 after removing two common powers for degree eight, and through degree seven for degree nine. The same successive division by pivots 8^(j+1) now asks for six integral reversal coordinates in T=X⁸−1. Translating by an even number of hole blocks multiplies the defect jet by an integral unit in 1+T, so only translation parity is needed; the geometric baseline jet divided by two is integral whenever b is a multiple of eight (coefficients binom(b,j+1)/2 for 0≤j≤5). At the two degree-eight onset shapes the fractional parts of the new reversal coordinate are:
```
gaps        parity even   parity odd
(16,320)        7/64         57/64
(32,192)       17/32         15/32
```
Those are the only lone sign masks in each parity that passed the lower five grades. This alone separates the exact octic onset rows from any degree-nine row.

## Two survivors of the sixth-coordinate screen, both impossible physically

At b=262144 pair slots, the known gap fence (8x−2)z≤b and 4|xz give 83,393 shapes. The six-coordinate test and nonnegative reversal count leave just:
- x=1,z=16,384, even a, no lone partners.
- x=1,z=32,768, odd a, lone mask 12, i.e. signs (−,−,+,+).

Use the [three signed quartics](https://github.com/eliottcassidy2000/math/blob/671e61c0d0c1639c530ec46dd30e640d55bb36ca/research/gilbreath-octic-signed-quartic-uniform-width-fence.md) normalized to take value 1 at the box center on the physical interval [−16,16]. They have |Q″|<1 and their full-bank absolute budget is at most (10/21)b+289 <125,120. Use **exact variance** instead of the support radius in the Taylor estimate. The positive box mass is 8z; its variance in pair slots is (z²−1)/48+3/128. In the odd case the lone correction is a positive sum of two equal intervals of length z at center offsets ±3/4 from the box center. Its mass is 2z and its variance in pair slots is (z²−1)/48+9/16. So both linear Taylor terms vanish. To get normalized variances multiply by (32/(b−1))². The resulting lower bounds for box(Q)−lone(Q) exceed 125,610 and 141,994 respectively. Both contradict the full-bank budget at every translation.

Every smaller dyadic width ≥2²⁰ would embed here with 64-slot neutral Thue–Morse blocks, whose signed contribution has a fixed zero of order four and at least six more orders from the sign word. Smaller widths already fail degree eight. This is a bound for virtual probes, not the arithmetic prime wall.

## Replay
```js
const kmax=4;
function choose(n,k){n=BigInt(n);let r=1n;for(let j=1n;j<=k;j++)r=r*(n-j+1n)/j;return r}
const U=Array.from({length:6},(_,j)=>{let f=[1n,0n,0n,0n,0n,0n];for(let q=0;q<j;q++){f=f.map((_,k)=>f.slice(0,k).reduce((s,c,l)=>s+c*choose(8,k-l),0n))}return f})
function test(x,z,e,report=false){
 const holes=[e,e+x,e+z,e+x+z], hs=new Set(holes);
 const lone=holes.map(i=>i^1).filter(i=>!hs.has(i));
 const touched=[...new Set([...holes,...lone])];
 const C=Array.from({length:8},(_,k)=>touched.reduce((s,i)=>s+BigInt(1-2*(i%2))*choose(4*i,k),0n));
 const A=Array.from({length:8},(_,k)=>holes.reduce((s,i,j)=>s+BigInt([1,-1,-1,1][j])*choose(4*i,k),0n));
 const vals=[];
 for(let m=0;m<1<<lone.length;m++){
  if(m.toString(2).replaceAll("0","").length!==lone.length/2)continue;
  const B=C.map((a,k)=>a+lone.reduce((s,i,j)=>s+BigInt((m>>j&1)*2-1)*choose(4*i,k),0n));
  const H=A.map((a,k)=>2n*a+(k===0?0n:A[k-1]-B[k-1]));
  if(H[0]||H[1])throw Error("zero");
  const c=[];
  for(let j=0;j<=5;j++){
    let v=-H[j+2];
    for(let l=0;l<j;l++)for(let p=0;p<=Math.min(3,j-l);p++)v-=2n*choose(4,p+1)*c[l]*U[l][j-p];
    let d=8n*U[j][j];
    if(v%d){if(j===5)vals.push([m,String(v),String(d),String((v%d+d)%d)]);break;}
    c.push(v/d);
  }
  if(c.length===6)vals.push([m,...c.map(String)]);
 }
 return vals
}


function atlas(b){let records=[],n=0;for(let x=1;(8*x-2)*(x+1)<=b;x++)for(let z=x+1;(8*x-2)*z<=b;z++){
 if(x*z%4)continue;n++;
 for(let e=0;e<2;e++)for(let [m,...c] of test(x,z,e)){
  if(c.length!==6)continue;
  const r=BigInt(b/2)+BigInt(c[0]);if(r<0n||r>BigInt(b))continue;records.push([x,z,e,m,String(r)]);
 }
}return {n,records}}
const r=atlas(262144);
if(JSON.stringify(r)!=='{"n":83393,"records":[[1,16384,0,0,"65535"],[1,32768,1,12,"32766"]]}')throw Error("atlas");
for(const [z,hasLone] of [[16384n,false],[32768n,true]]){
 const b=262144n, K=(b-1n)**2n;
 // Variances share the denominator 384*K, after the factor 32².
 const d=384n*K;
 const Vb=1024n*(8n*(z*z-1n)+9n);
 const Vl=1024n*(8n*(z*z-1n)+216n);
 const need=8n*z*(2n*d-Vb)-(hasLone?2n*z*(2n*d+Vl):0n);
 if(21n*need<=2n*d*(10n*b+21n*289n))throw Error("signed quartic exclusion");
}

```
