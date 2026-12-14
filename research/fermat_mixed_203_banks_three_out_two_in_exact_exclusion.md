# Neither 203-slot Fermat seed shrinks by three-out/two-in

**Exact local exclusion.** With every nonconstant large-prime slot kept, no three-out/two-in move reduces either of the two published 203-slot small banks to 202. This also holds at all three known two-for-two exits from the first bank, and at the third exit followed by its known neutral single swap. All moves preserve the 21 marked slots. This does **not** prove there is no 202-slot bank or that these six seeds comprise the whole 203-slot exchange component.

| Seed | Opposite pairs at distance 79–81 | Removal triples with no triple debt | Triple leaves at least two possible incoming slots | Tested incoming pairs |
|---|---:|---:|---:|---:|
| [First 203](https://github.com/eliottcassidy2000/math/blob/253106795de6cdfd5a247edc230cae7db445b7d8/research/fermat_mixed_endpoint_203_small_slots_two_neutral_moves.md) | 347 | 19,182 | 3 | 5 |
| [Second 203](https://github.com/eliottcassidy2000/math/blob/26dfbbdec1e6e8a9144d09bd0a00aa20c8a1ee23/research/fermat_mixed_endpoint_second_203_and_failed_fringe_splice_20261214.md) | 355 | 35,192 | 10 | 17 |
| First paired exit | 352 | 20,804 | 0 | 0 |
| Second paired exit | 348 | 19,362 | 3 | 3 |
| Third paired exit | 340 | 22,923 | 10 | 21 |
| Third paired exit, then 478→1576 | 345 | 22,269 | 7 | 16 |

The paired exits are those of the [exact 203-slot exchange census](https://github.com/eliottcassidy2000/math/blob/a4b3e79aad3f422d5f4e85ce28befd913a9c18cd/research/fermat_endpoint_203_neutral_pair_exits_20261214.md). The 62 tested incoming pairs are counted with their deletion triples, not as 62 distinct unordered slot pairs.

## Why the search is exhaustive

On the two opposite-residue rectangles the distance target is 79. Only current distances 79,80,81 can fail after at most three removals. For each chosen removal triple, record the new separation debt: reject a debt of three, require both additions to cover all debt-two rows, then ask if their union covers all remaining debt-one rows. This test is exact for the opposite rectangles, and their failure alone rules out full feasibility. Adding constant raw slot 0 cannot improve on any unused nonconstant slot, so omitting it from the incoming list is harmless. The replay tests every unordered optional removal triple and every distinct eligible incoming pair.

The [exceptional puncture counting proof](https://github.com/eliottcassidy2000/math/blob/4c6d34ec5f0e18b827bf1aaf9cbba210eb097a6d/research/fermat_exceptional_puncture_projective_plane_tight_pair_bound_20261214.md) transposes a related cover into slot incidence; here the cover is exact rather than fractional and preserves the names of the few residual phase pairs. The [Petersen probe](https://github.com/eliottcassidy2000/math/blob/c91e4278f24a1d1f0fe2f041749c638b78613778/research/petersen_switch_exact_anonymous_probe_distance.md) provides another example where a named third-order read changes what pairs can tell us. The [literal flip tally](https://github.com/eliottcassidy2000/math/blob/19e340ec76dd35faba2fd1b85918712e1425ed04/05-knowledge/results/exact_tiling_s90df.out) motivates treating the six actual states separately, and the [runner pair-witness audit](https://github.com/eliottcassidy2000/math/blob/6e30594478655195c2484f4354a77b19af293fec/07-reflections/leveraging-the-toolkit-an-exact-rational-covering-min-and-a-sharpened-wall-a-boxeph-S224.md) motivates the rigorous finite residual layer. No transfer to an open conjecture is asserted.

## Replay (JavaScript)

```js
function sqpow(a,n,p){let z=1%p;for(;n;n=Math.floor(n/2),a=a*a%p)if(n%2)z=z*a%p;return z;}
function board(p,o,n){
 const a=sqpow(2,sqpow(2,n-1,o),p),C=sqpow(2,2*n+3,p);
 return [a,C];
}
function bits(p,o,n,S){
 const [a,C]=board(p,o,n),F=(a*a+1)%p,r=new Uint32Array(Math.ceil(p/32));
 for(let k=0,x=(a+1)%p;k<p;k++,x=(x+C)%p)if(S[(x*x%p-F+p)%p])r[k>>5]|=1<<(k%32);
 return r;
}
function pop(x){x-=x>>>1&0x55555555;x=(x&0x33333333)+(x>>>2&0x33333333);return ((x+(x>>>4)&0x0f0f0f0f)*0x01010101)>>>24;}




const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961];

let K=[3,7,24,26,31,35,41,42,63,74,75,79,90,98,99,112,113,116,119,143,145,149,151,182,190,199,201,208,215,217,244,262,263,265,282,290,315,317,370,375,380,394,398,408,409,429,439,453,455,466,473,478,512,513,528,540,561,570,592,630,635,636,647,654,672,681,687,689,704,706,723,724,728,736,761,768,770,773,776,778,786,793,802,812,813,848,892,894,895,903,911,920,926,928,943,961,1017,1046,1070,1100,1123,1131,1164,1194,1199,1210,1211,1219,1220,1237,1242,1252,1259,1287,1293,1307,1336,1347,1356,1366,1378,1379,1395,1407,1410,1425,1477,1482,1484,1503,1505,1507,1517,1570,1600,1609,1617,1623,1630,1660,1680,1688,1694,1766,1773,1777,1786,1794,1798,1802,1803,1815,1824,1825,1846,1884,1898,1906,1914,1921,1956,1958,1988,1993,2037,2051,2066,2072,2073,2096,2103,2109,2127,2131,2132,2144,2151,2157,2193,2226,2228,2233,2255,2259,2268,2269,2270,2288,2310,2312,2314,2319,2322,2329,2373,2391,2399,2401,2420,2469,2480,2491,2493,2501,2513];
const p=2521,q=274177;
function rows(p,o,n){const S=new Uint8Array(p);for(let i=0;i<p;i++)S[i*i%p]=1;return Array.from({length:n},(_,i)=>bits(p,o,i+8,S));}

const S=new Uint8Array(p);for(let i=0;i<p;i++)S[i*i%p]=1;
const M=rows(p,1260,1260),mand=new Set(A);
const cap=79;
const width=M[0].length;
function find(K,maxSlack=2){
 const words=new Uint32Array(width);for(const k of K)words[k>>5]|=1<<(k&31);
 const stride=Math.ceil(K.length/32), packed=new Uint32Array(1260*stride);
 for(let a=0;a<1260;a++)for(let j=0;j<K.length;j++){const k=K[j];if(M[a][k>>5]>>>(k&31)&1)packed[a*stride+(j>>5)]|=1<<(j&31);}
 const near=[];
 for(let a=0;a<1260;a++)for(let b=a+2;b<1260;b+=4){
  let d=0;for(let w=0;w<stride;w++)d+=pop(packed[a*stride+w]^packed[b*stride+w]);
  if(d<=cap+maxSlack){const z=new Uint32Array(width);for(let w=0;w<width;w++)z[w]=M[a][w]^M[b][w];near.push({a,b,d,z});}
 }
 return {near,words};
}
const take=(r,k)=>r.z[k>>5]>>>(k&31)&1;
function step(K){
 const {near,words}=find(K,1),N=near.filter(x=>x.d===cap).length;
 const sel=K.filter(x=>!mand.has(x)), left=new Uint32Array(width);
 let fixes=[];
 for(let a=0;a<sel.length;a++)for(let b=0;b<a;b++){
  let kills=false;
  for(let w=0;w<width;w++)left[w]=~words[w];
  left[width-1]&=(1<<(p%32))-1;
  for(const r of near){
   const n=take(r,sel[a])+take(r,sel[b]),debt=n-(r.d-cap);
   if(debt>1){kills=true;break;}
   if(debt===1)for(let w=0;w<width;w++)left[w]&=r.z[w];
  }
  if(kills)continue;
  for(let w=0;w<width;w++)for(let x=left[w];x;x&=x-1){
   const k=w*32+31-Math.clz32(x&-x);
   fixes.push([sel[a],sel[b],k]);
  }
 }
 return {N,n:near.length,fixes};
}



const B2=K.filter(k=>![398,2103,1410,199,894,1803,1395].includes(k)).concat(779,823,2365,1841,242);
function scan(K){
 const {near,words}=find(K,2);
 const slot=Array.from({length:p},(_,k)=>near.reduce((z,r,i)=>take(r,k)?z|(1n<<BigInt(i)):z,0n));
 const mask=d=>near.reduce((z,r,i)=>r.d===d?z|(1n<<BigInt(i)):z,0n), T=mask(79),F=mask(80),G=mask(81);
 const I=near.map((_,i)=>1n<<BigInt(i)),sel=K.filter(k=>!mand.has(k)),left=new Uint32Array(width), avail=new Set(K);
 const pool0=Array.from({length:p-1},(_,i)=>i+1).filter(i=>!avail.has(i));
 let eligible=0,debt2possible=0,testPairs=0,best=null;
 for(let i=0;i<sel.length;i++)for(let j=0;j<i;j++){
   const X=slot[sel[i]],Y=slot[sel[j]], XY=X&Y;
   for(let k=0;k<j;k++){
    const Z=slot[sel[k]],three=XY&Z;if(three&T)continue;
    eligible++;
    const two=XY|(X&Z)|(Y&Z);
    const double=(two&T)|(three&F);
    const need=(((X|Y|Z)&T)|(two&F)|(three&G))&~double;
    let pool;
    if(!double)pool=pool0;
    else {
      left.fill(0xffffffff);
      let alive=true;
      for(let d=0;d<near.length;d++)if(double&I[d]){
        let z=0;for(let w=0;w<width;w++){left[w]&=near[d].z[w];z|=left[w];}
        if(!z){alive=false;break;}
      }
      if(!alive)continue;
      pool=[];
      for(let w=0;w<width;w++)for(let z=left[w]&~words[w];z;z&=z-1){const a=32*w+31-Math.clz32(z&-z);if(a>0&&a<p)pool.push(a);}
    }
    if(pool.length<2)continue;
    debt2possible++;
    for(let a=0;a<pool.length;a++){const missing=need&~slot[pool[a]];
     for(let b=0;b<a;b++){testPairs++;if((missing&~slot[pool[b]])===0n){
       best=[sel[i],sel[j],sel[k],pool[a],pool[b]];return {nums:near.length,eligible,debt2possible,testPairs,best};
     }}
    }
   }
 }
 return {nums:near.length,eligible,debt2possible,testPairs,best};
}

const A1=[[[920,681],[572]],[[812],[2346]],[[1802],[1261]],[[770,217],[2355]]].reduce((C,[a,b])=>C.filter(k=>!a.includes(k)).concat(b),K).sort((a,b)=>a-b);
const E=[[[706,636],[1281,1837]],[[2109,98],[1281,1640]],[[2355,706],[1659,1970]],[[2355,706,478],[1659,1970,1576]]].map(([a,b])=>A1.filter(k=>!a.includes(k)).concat(b).sort((a,b)=>a-b));
const B=[A1,B2,...E];
if(B.some(C=>C.length!==203||new Set(C).size!==203||A.some(a=>!C.includes(a))))throw Error("seeds");
const checks=B.map(scan).map(o=>[o.nums,o.eligible,o.debt2possible,o.testPairs,o.best]);
if(JSON.stringify(checks)!=="[[347,19182,3,5,null],[355,35192,10,17,null],[352,20804,0,0,null],[348,19362,3,3,null],[340,22923,10,21,null],[345,22269,7,16,null]]")throw Error(checks);

```
