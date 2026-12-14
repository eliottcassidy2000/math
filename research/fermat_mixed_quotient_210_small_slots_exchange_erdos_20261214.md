# 210 small slots at the mixed Fermat quotient ceiling

Starting from the [213-slot certificate](https://github.com/eliottcassidy2000/math/blob/40612e3fb7461e18737447a2c1740c432e003cee/research/fermat_mixed_ceiling_small_rail_158_213_20261214.md), three two-for-one exchanges give **210** total 2521 slots. Keep the same omitted 274177 slots {0,257,95373}, and all original mandatory reads at both primes. This recovers the quotient at 68,400 wrong replies, not the full phase. The previously certified lower bound for this fixed large bank is 162.

Remove {18,27} and add 993. Then remove {96,184} and add 110. Finally remove {399,883} and add 1036.

The named-pair exchange rule is exact: for a pair whose required distance is (t), current distance less than (t+2) is the only place to test a two-for-one exchange. At distance (t), one cannot remove two separators, and if one is removed the incoming slot must replace it. At distance (t+1), only the double loss needs the incoming slot. Search only the two difficult opposite-residue rectangles, then check adjacent residues separately. All opposite minima remain at 81, and the adjacent minimum remains at least 73 versus the requirement of 45. The replay independently checks the displayed final bank.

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



const W=[2,24,31,47,57,58,78,79,110,119,127,146,158,193,207,226,227,230,240,251,262,272,273,285,291,296,328,329,342,360,363,371,398,428,444,451,453,461,483,492,496,498,513,570,595,611,622,644,656,662,664,669,675,680,706,711,716,722,724,736,746,792,815,862,864,909,911,914,916,922,930,932,948,961,971,982,986,990,993,996,1000,1002,1015,1029,1032,1035,1036,1051,1059,1066,1069,1086,1103,1106,1127,1154,1173,1207,1225,1242,1244,1250,1271,1273,1274,1280,1286,1307,1316,1328,1336,1378,1382,1390,1402,1414,1422,1452,1454,1455,1458,1466,1474,1483,1502,1504,1515,1517,1527,1534,1536,1546,1551,1572,1575,1588,1617,1622,1623,1629,1653,1674,1703,1729,1760,1782,1812,1824,1841,1855,1856,1862,1869,1906,1908,1909,1917,1921,1945,1973,1993,2011,2021,2024,2030,2033,2046,2092,2096,2131,2142,2152,2154,2171,2180,2193,2204,2212,2219,2227,2231,2246,2252,2254,2255,2266,2269,2275,2298,2306,2312,2317,2327,2338,2358,2380,2403,2416,2418,2428,2442,2456,2463,2465,2466,2473,2491,2493,2513,2518];
const mandatory=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961];
function all(p,o,L){
 const S=new Uint8Array(p);for(let i=0;i<p;i++)S[i*i%p]=1;
 return Array.from({length:L},(_,i)=>bits(p,o,i+8,S));
}
const dist=(x,y)=>x.reduce((a,v,j)=>a+pop(v^y[j]),0),get=(r,k)=>(r[k>>5]>>>(k%32))&1;
function assert(c){if(!c)throw Error("certificate");}
assert(new Set(W).size===210&&W.every(k=>k>=0&&k<2521)&&mandatory.every(k=>W.includes(k)));
const dropped=[0,257,95373],big=all(274177,128,64);
const need=Array.from({length:4},()=>[0,0,0,0]);
for(let i=0;i<64;i++)for(let j=i+1;j<64;j++)if((i>>>2)!==(j>>>2)){
 const d=dist(big[i],big[j])-dropped.reduce((z,k)=>z+(get(big[i],k)^get(big[j],k)),0);
 const r=i%4,t=j%4;
 need[r][t]=need[t][r]=Math.max(need[r][t],136801-d);
}
assert(need.flat().join()==="0,45,81,45,45,0,45,81,81,45,0,45,45,81,45,0");
const U=all(2521,1260,1260).map(row=>{
 const out=new Uint32Array(Math.ceil(W.length/32));
 W.forEach((k,j)=>{if(get(row,k))out[j>>5]|=1<<(j%32);});return out;
});
const min=Array.from({length:4},()=>Array(4).fill(Infinity));
for(let i=0;i<1260;i++)for(let j=i+1;j<1260;j++)if(i%4!==j%4){
 const d=dist(U[i],U[j]),r=i%4,t=j%4;assert(d>=need[r][t]);
 min[r][t]=min[t][r]=Math.min(min[r][t],d);
}
console.log(min);
```
