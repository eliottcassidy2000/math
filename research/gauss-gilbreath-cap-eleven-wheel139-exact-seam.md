# Exact cap-eleven adjacency coverage through 139

For [Hadamard's five banks](https://github.com/eliottcassidy2000/math/blob/a91a72aba5d678a5517f60f2c5851f4373c16794/research/hadamard-gilbreath-cap-eleven-adjacency-guard-311-and-wheel-139.md), the exact joint maximum is **66 of the 122 residual holes**. Every phase leaves at least 56 requiring a factor above 139. Exactly 481 residue tuples reach 66, with 481 distinct covered sets. There are 36 always-covered and 23 never-covered offsets among the optimal phases. The four offsets 252,606,908,1550 from [Littlewood's opposite extremum](https://github.com/eliottcassidy2000/math/blob/72e3ea598bc3137f99f4af31f2a474b4ead1613d/research/littlewood-gilbreath-cap-eleven-unavoidable-composite-antichain.md) also belong to this always-covered core.

For mask U_i from bank i, set d_i=M_i−|U_i| relative to its individual maximum. The total loss from 69 is the sum of the d_i and of the overlaps |U_i ∩ (U_1 ∪ ... ∪ U_{i−1})|. Each charge is nonnegative. For threshold 66, only masks with individual deficits at most three can contribute. Keep those masks and multiplicities, then recurse with the remaining loss budget. This is a local coverage result, not a prime witness.

Standalone Node replay:

```js
const Z=[0,20,42,56,62,66,68,90,98,108,116,138,140,150,168,188,206,210,228,248,270,278,300,320,338,348,350,366,380,396,398,408,410,432,440,462,476,482,486,492,506,528,536,558,578,600,608,630,650,668,678,696,716,738,746,768,788,810,812,822,830,852,860,870,878,900,902,912,920,942,956,962,966,968,990,992,996,1008,1028,1050,1052,1068,1070,1092,1106,1122,1136,1158,1160,1182,1190,1200,1208,1230,1232,1242,1250,1272,1286,1308,1316,1326,1328,1350,1370,1388,1392,1410,1430,1442,1446,1448,1470,1472,1476,1482,1496,1518,1526,1536,1538,1560,1580,1602,1616,1622,1626,1628,1650,1652,1662,1680,1700,1718,1722,1740,1760,1778,1788,1806,1826], G=[[[73,89,131,107],14],[[97,53,71,67],17],[[137,59,103,61],16],[[101,139,79,113],13],[[83,127,109],9]], expected={"count":481,"tuples":481,"unions":481,"core":[2,128,132,146,252,258,272,306,326,342,458,570,660,662,690,780,782,908,926,936,978,986,1020,1206,1266,1358,1418,1466,1490,1550,1656,1710,1736,1766,1782,1802],"absent":[30,32,156,402,426,446,546,588,720,728,756,836,1040,1110,1248,1292,1298,1332,1362,1638,1728,1748,1818]};
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(d=>p%d);
const ps=Array.from({length:140},(_,j)=>j).filter(j=>j>=3&&prime(j));
const valid=p=>Array.from({length:p},(_,r)=>r).filter(r=>Z.every(h=>(h+r)%p!==0));
if(JSON.stringify(G.flatMap(([g])=>g).sort((a,b)=>a-b))!==JSON.stringify(ps.filter(p=>p>47)))throw Error("partition");
const forced=ps.filter(p=>p<=47).map(p=>{const a=valid(p);if(a.length!==1)throw Error("phase");return [p,a[0]];});
const H=Array.from({length:914},(_,i)=>2*i).filter(h=>!Z.includes(h)&&forced.every(([p,r])=>(h+r)%p!==0));
if(Z.length!==141||H.length!==122)throw Error("positions");
const pc=n=>{n-=(n>>>1)&0x55555555;n=(n&0x33333333)+((n>>>2)&0x33333333);return (((n+(n>>>4))&0x0f0f0f0f)*0x01010101)>>>24;};
const L=G.map(([g,C])=>{
 const B=g.map(p=>valid(p).map(r=>{const a=[0,0,0,0];H.forEach((h,i)=>{if((h+r)%p===0)a[i>>5]|=1<<(i&31)});return a;}));
 const M=Array.from({length:4},()=>new Map());
 function go(i,a,b,c,d){
  if(i===g.length){const loss=C-pc(a)-pc(b)-pc(c)-pc(d);if(loss<0)throw Error("bank max");if(loss>=4)return;const key=[a,b,c,d].join(",");const t=M[loss].get(key);if(t)t[4]++;else M[loss].set(key,[a,b,c,d,1]);return;}
  for(const [w,x,y,z] of B[i])go(i+1,a|w,b|x,c|y,d|z);
 }go(0,0,0,0,0);if(!M[0].size)throw Error("bank witness");return M.map(m=>[...m.values()]);
}).sort((a,b)=>a[0].length-b[0].length);
const U=new Set(),I=[-1,-1,-1,-1],O=[0,0,0,0];let count=0,tuples=0;
function go(i,a,b,c,d,left,ways){
 if(i===L.length){if(left!==0)throw Error("coverage exceeds 66");count++;tuples+=ways;const v=[a,b,c,d];U.add(v.join(","));for(let j=0;j<4;j++){I[j]&=v[j];O[j]|=v[j];}return;}
 for(let j=0;j<=left;j++)for(const [w,x,y,z,mult] of L[i][j]){
  const k=j+pc(a&w)+pc(b&x)+pc(c&y)+pc(d&z);
  if(k<=left)go(i+1,a|w,b|x,c|y,d|z,left-k,ways*mult);
 }
}go(0,0,0,0,0,3,1);
const core=H.filter((_,i)=>Boolean(I[i>>5]&(1<<(i&31))));
const absent=H.filter((_,i)=>!(O[i>>5]&(1<<(i&31))));
const out={count,tuples,unions:U.size,core,absent};
if(JSON.stringify(out)!==JSON.stringify(expected))throw Error(JSON.stringify(out));
console.log(out);
```
