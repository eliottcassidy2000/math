# A 205-small-slot witness at the mixed Fermat quotient ceiling

At **68,400 wrong replies**, the fixed distinct-slot quotient minimum is now bracketed by **274,340–274,381 total slots**. The upper construction reads every nonconstant slot at 274177 and **205** at 2521, including all mandatory slots. It removes two slots from the previous total witness of 274,383 by changing only the small bank. The [global lower bound](https://github.com/eliottcassidy2000/math/commit/3a4b15dba6d861126293dfbbb02e7ca89930532c) already considers all zero-, one- and two-nonconstant-large-omission cases, not just this construction.

Start from the [207-slot witness](https://github.com/eliottcassidy2000/abstract-structures/commit/1f8fd83fe0e94c31ee4ec6b45c67f6584ee52032). Change the small slots as follows:
1. Remove 2 and 371; insert 225.
2. Remove 18, 193 and 922; insert 384 and 694.

The searches use the [six exact CRT rectangles](https://github.com/eliottcassidy2000/abstract-structures/commit/c9e4bf1f9a2d21c1f43d11193043f9bc74aabb5d). A near-tight pair either rules out a deletion pattern immediately, requires all new columns to separate it, or requires at least one of the new columns. The final check below searches **all** relevant pairs, not just the near-tight filter.

For the two opposite small residue rectangles, the new minima are 79 and 79. For adjacent rectangles (0,1), (1,2), (2,3), (3,0) the minima are 70,70,72,72. All clear the required 43. Across different quotient labels, the large bank has minimum 136,802 in each equal-residue block, 136,758 in each adjacent rectangle and 136,722 in each opposite rectangle. The omitted large slot 0 is constant. Exactly adding the per-rectangle minima gives a global quotient distance of **136,801**, enough for the stated error budget. The construction does not decode the full CRT phase or test primality.

```js
const r=(function(){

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


const A=[513,724,2491,2255,1921,736,1336,1242,2493,79,911,453,1906,1517,31,2131,1623,2312,2096,2513,961],B=[230600,211838,113579,173483,50230,213198,267043,42555,155399,94949];

function words(p,o,L,Q){
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return Array.from({length:L},(_,i)=>{const[a,C]=board(p,o,i+8),F=(a*a+1)%p;return Q.reduce((z,k,j)=>{const x=(a+1+C*k)%p;return z|(sq[(x*x%p-F+p)%p]<<j);},0);});
}


const X=[24,27,31,47,57,58,78,79,119,146,158,184,207,226,227,230,240,251,262,272,273,285,291,296,328,329,342,360,363,398,399,428,444,451,453,461,483,492,496,513,570,595,611,622,644,656,662,664,669,675,680,706,711,716,722,724,736,746,792,815,862,864,883,909,911,914,916,930,932,948,961,971,982,986,990,996,1000,1002,1015,1029,1032,1035,1051,1059,1066,1069,1086,1106,1127,1154,1173,1207,1225,1242,1244,1250,1271,1273,1274,1280,1286,1307,1316,1328,1336,1378,1382,1390,1402,1414,1422,1452,1454,1455,1458,1466,1474,1483,1502,1504,1515,1517,1527,1534,1536,1546,1551,1572,1575,1588,1617,1622,1623,1629,1653,1674,1703,1729,1760,1782,1812,1824,1841,1855,1856,1862,1869,1906,1908,1917,1921,1945,1973,1993,2011,2021,2024,2030,2033,2046,2092,2096,2131,2142,2152,2154,2171,2180,2193,2204,2212,2219,2227,2231,2246,2252,2255,2266,2269,2275,2298,2306,2312,2317,2327,2338,2358,2380,2403,2416,2418,2428,2442,2456,2463,2465,2466,2473,2491,2493,2513,2518,225,384,694];
const keep=B.concat([133547,135026]);
if(X.length!==205||new Set(X).size!==205||X.some(x=>x<0||x>=2521)||A.some(x=>!X.includes(x))||keep.includes(0))throw Error("selection");
const S=new Uint8Array(2521);
for(let i=0;i<S.length;i++)S[i*i%S.length]=1;
const W=Array.from({length:1260},(_,i)=>{
 const [a,C]=board(2521,1260,i+8),F=(a*a+1)%2521;
 const V=new Uint32Array(7);
 for(let j=0;j<X.length;j++){const x=(a+1+C*X[j])%2521;V[j>>5]|=S[(x*x%2521-F+2521)%2521]<<(j&31);}
 return V;
});
const small=Array.from({length:4},()=>Array(4).fill(999));
for(let i=1;i<1260;i++)for(let j=0;j<i;j++)if((i&3)!==(j&3)){
 let d=0;for(let k=0;k<7;k++)d+=pop(W[i][k]^W[j][k]);
 const a=i&3,b=j&3;small[a][b]=small[b][a]=Math.min(small[a][b],d);
}
const p=274177,T=new Uint8Array(p);
for(let x=0;x<p;x++)T[x*x%p]=1;
const H=Array.from({length:64},(_,i)=>bits(p,128,i+8,T)),large=Array.from({length:4},()=>Array(4).fill(999999));
for(let i=1;i<64;i++)for(let j=0;j<i;j++)if(i>>2!==j>>2){
 let d=0;for(let k=0;k<H[i].length;k++)d+=pop(H[i][k]^H[j][k]);
 if((H[i][0]^H[j][0])&1)throw Error("nonconstant zero");
 const a=i&3,b=j&3;large[a][b]=large[b][a]=Math.min(large[a][b],d);
}
let mn=Infinity;for(let a=0;a<4;a++)for(let b=0;b<4;b++)mn=Math.min(mn,large[a][b]+(a===b?0:small[a][b]));
if(mn!==136801)throw Error(JSON.stringify({mn,large,small}));

return {mn,large,small};
})();
if(JSON.stringify(r.small)!=="[[999,70,79,72],[70,999,70,79],[79,70,999,72],[72,79,72,999]]")throw Error("small minima");
console.log(r);
```
