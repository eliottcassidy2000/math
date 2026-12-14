# Small-prime budget at the mixed Fermat quotient ceiling

At **68,400** adversarial wrong replies, any fixed distinct-slot bank retaining the 21 original small-prime slots needs at least **158 total small-prime slots**, even if all large-prime slots are available. With Erdős's [three large omissions](https://github.com/eliottcassidy2000/math/blob/5e8a5952f4f53e0a2a94cacc4b368a20da69acf2/research/fermat_phase_physical_ceiling_critical_cycle_packing_erdos_20261214.md) at `0,257,95373` the lower bound rises to **162**, and the explicit certificate below needs only **213**. Thus the small-prime count for that fixed maximum-saving large bank lies in [162,213]. The exact small minimum remains open; only quotient recovery is claimed.

For different large-phase classes, group legal CRT pairs by phase residues modulo 4. In each pair of residues the smallest joint distance is the sum of the separately minimized distances: any small pair and any large pair with those residues combine, and the two rails have disjoint slots. Minimize on the large rail across different quotient labels first. To reach Hamming distance 136801 (correct 68,400 errors), the small rail needs at least 43 on adjacent residues and 79 on opposite residues if all large slots are kept; with the three omissions the demands are 45 and 81. The diagonal demands are zero in both cases.

Set N=315, the number of 2521-phase rows in a residue. A small slot with one counts w_0 through w_3 spends exactly
```
N(w_0+w_1+w_2+w_3) - 2(w_0 w_2+w_1 w_3)
```
units on the two opposite-residue complete bipartite graphs. Every opposite pair needs the indicated distance, so sum the 2N² constraints. The 21 retained slots pay 2084381 units; an unretained slot pays at most 99548. Even 136 new slots leave a deficit at demand 79, and 140 leave a deficit at demand 81. The replay also computes the exact sorted capacity bound, which gives the same integer thresholds. Using all large slots is a relaxation, so the 158 lower bound applies to every allowed omission pattern.

The 213-slot bank has adjacent-residue minimum distances 75,75,76,74 in cyclic order; both opposite minima are exactly 81. It retains the mandatory small bank, and the large bank retains all mandatory reads. The bank was found by adding distinct slots that cover many still-deficient named pairs, then deleting redundant slots; search heuristics play no role in the exact certificate. A candidate below 213 must target the opposite pairs; the displayed adjacent cuts have substantial slack.

Related: the [earlier mixed capacity bound](https://github.com/eliottcassidy2000/math/blob/8e3302bc9e898ee9dc8ec076c9c2200a41475ded/research/fermat_phase_physical_cut_supply_20261214.md) uses the total cuts over all quotient pairs. At the ceiling, charging the smallest large-rail distances first exposes the small-rail obligation. See its April Paley, August Lucas-box and October Sturmian archive draws.

## Exact replay (wrap this block in a JavaScript function)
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



function list(p,o,n){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:n},(_,i)=>bits(p,o,i+8,sq));
}
const L=list(274177,128,64),S=list(2521,1260,1260);
function dist(a,b){let z=0;for(let k=0;k<a.length;k++)z+=pop(a[k]^b[k]);return z;}

function audit(del){
const need=Array.from({length:4},()=>Array(4).fill(0));
const bit=(row,k)=>row[k>>5]>>>(k&31)&1;
for(let i=0;i<64;i++)for(let j=0;j<i;j++)if((i>>2)!==(j>>2)){
 const d=dist(L[i],L[j])-del.reduce((v,k)=>v+(bit(L[i],k)^bit(L[j],k)),0),a=i%4,b=j%4;
 need[a][b]=need[b][a]=Math.max(need[a][b],136801-d);
}
const must=new Set([513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961]);
let init=0,avail=[];
for(let k=0;k<2521;k++){
 let w=[0,0,0,0];for(let i=0;i<1260;i++)w[i%4]+=bit(S[i],k);
 let z=315*w.reduce((a,b)=>a+b,0)-2*(w[0]*w[2]+w[1]*w[3]);
 if(must.has(k))init+=z;else avail.push(z);
}
let dem=(need[0][2]+need[1][3])*315**2-init;
avail.sort((a,b)=>b-a);
let i=0;while(dem>0)dem-=avail[i++];
return {need,init,first:avail.slice(0,5),last:avail[i-1],i,total:i+must.size,over:-dem};
}

const witness=[2,18,24,27,31,47,57,58,78,79,96,119,127,146,158,184,193,207,226,227,230,240,251,262,272,273,285,291,296,328,329,342,360,363,371,398,399,428,444,451,453,461,483,492,496,498,513,570,595,611,622,644,656,662,664,669,675,680,706,711,716,722,724,736,746,792,815,862,864,883,909,911,914,916,922,930,932,948,961,971,982,986,990,996,1000,1002,1015,1029,1032,1035,1051,1059,1066,1069,1086,1103,1106,1127,1154,1173,1207,1225,1242,1244,1250,1271,1273,1274,1280,1286,1307,1316,1328,1336,1378,1382,1390,1402,1414,1422,1452,1454,1455,1458,1466,1474,1483,1502,1504,1515,1517,1527,1534,1536,1546,1551,1572,1575,1588,1617,1622,1623,1629,1653,1674,1703,1729,1760,1782,1812,1824,1841,1855,1856,1862,1869,1906,1908,1909,1917,1921,1945,1973,1993,2011,2021,2024,2030,2033,2046,2092,2096,2131,2142,2152,2154,2171,2180,2193,2204,2212,2219,2227,2231,2246,2252,2254,2255,2266,2269,2275,2298,2306,2312,2317,2327,2338,2358,2380,2403,2416,2418,2428,2442,2456,2463,2465,2466,2473,2491,2493,2513,2518];
if(new Set(witness).size!==213||witness.some(k=>k<0||k>=2521))throw Error("bad witness");
const mandatory=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961];
if(mandatory.some(k=>!witness.includes(k)))throw Error("lost retained slot");
const drop=[0,257,95373], full=audit([]), dropped=audit(drop);
if(full.total!==158||dropped.total!==162||dropped.need.flat().join()!=="0,45,81,45,45,0,45,81,81,45,0,45,45,81,45,0")
 throw Error("endpoint demand");
const small=S.map(row=>{
 const word=new Uint32Array(7);
 witness.forEach((k,i)=>word[i>>5]|=(row[k>>5]>>>(k&31)&1)<<(i&31));
 return word;
});
const mind=Array.from({length:4},()=>Array(4).fill(Infinity));
for(let i=0;i<1260;i++)for(let j=0;j<=i;j++){
 const v=dist(small[i],small[j]),r=i%4,t=j%4;
 mind[r][t]=mind[t][r]=Math.min(mind[r][t],v);
}
if(mind.flat().join()!=="0,75,81,74,75,0,75,81,81,75,0,76,74,81,76,0")throw Error("small distances");
for(let r=0;r<4;r++)for(let t=0;t<4;t++)if(mind[r][t]<dropped.need[r][t])throw Error("unmet distance");
return {full,dropped,mind};

```
