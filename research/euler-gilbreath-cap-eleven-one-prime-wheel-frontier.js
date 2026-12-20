#!/usr/bin/env node
"use strict";
// Extends the exact wheel-through-139 certificate b729c044c6061cb365997bfb0f778c05e5e58a6a.
// Max union with a new prime p is <= max(66+gain on old optima, 65+raw max).
// Except p=151 this upper bound equals the witness. At 151 it also equals
// the witness: both raw size-four phases intersect every old optimum.
const out=(()=>{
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
const opts=[];const U=new Set(),I=[-1,-1,-1,-1],O=[0,0,0,0];let count=0,tuples=0;
function go(i,a,b,c,d,left,ways){
 if(i===L.length){if(left!==0)throw Error("coverage exceeds 66");count++;tuples+=ways;const v=[a,b,c,d];U.add(v.join(","));opts.push(v);for(let j=0;j<4;j++){I[j]&=v[j];O[j]|=v[j];}return;}
 for(let j=0;j<=left;j++)for(const [w,x,y,z,mult] of L[i][j]){
  const k=j+pc(a&w)+pc(b&x)+pc(c&y)+pc(d&z);
  if(k<=left)go(i+1,a|w,b|x,c|y,d|z,left-k,ways*mult);
 }
}go(0,0,0,0,0,3,1);
const core=H.filter((_,i)=>Boolean(I[i>>5]&(1<<(i&31))));
const absent=H.filter((_,i)=>!(O[i>>5]&(1<<(i&31))));
const out={count,tuples,unions:U.size,core,absent};


const R=valid(151).map(r=>[r,H.filter(h=>(h+r)%151===0)]);
const wins=R.filter(([r,M])=>M.length===4);
return {wins,all:oneResult()};
function oneResult(){return [149,151,157,163,167,173,179,181,191,193,197,199,211].map(p=>{
let best=-1,ways=0,P=new Set(),max=0;
for(const r of valid(p)){const m=[0,0,0,0];H.forEach((h,i)=>{if((h+r)%p===0)m[i>>5]|=1<<(i&31);});
max=Math.max(max,m.reduce((n,x)=>n+pc(x),0));for(const v of opts){const d=m.reduce((n,x,i)=>n+pc(x&~v[i]),0);if(d>best){best=d;ways=0;P.clear();}if(d===best){ways++;P.add(r);}}}
return [p,max,best,ways,[...P]];});}

})();
if(JSON.stringify(out)!=="{\"wins\":[[121,[30,332,936,1238]],[149,[2,606,908,1512]]],\"all\":[[149,3,3,40,[62]],[151,4,3,481,[27]],[157,2,2,1168,[1,18,57,76,110,153,156]],[163,3,3,306,[87]],[167,3,2,656,[45,71,75,98,122,129,158,164]],[173,3,2,927,[86,101,106,110,124,135,146]],[179,3,2,1071,[19,34,151,175]],[181,3,2,2490,[40,89,141,149,150,151,169,170,172]],[191,2,2,2025,[36,70,73,89,100,119,127,142,185]],[193,3,3,95,[99]],[197,3,2,2193,[3,30,32,45,101,152,165]],[199,3,2,1344,[37,103,148,171,172,195]],[211,3,3,334,[115]]]}") throw Error("frontier changed");
console.log(out.all.map(([p,m,g,ways])=>({p,raw:m,exact:Math.max(66+g,65+m),optimalOldExtensions:ways})));
console.log("Raw four-hole phases at 151:",out.wins);
