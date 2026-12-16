// Run with Node. Enumerates the base 19# components and solves all remaining wheel constraints.
// No primality heuristic enters the upper bound.
const base=(G,ps)=>{
 let W=1,R=[0];
 for(const p of ps){const V=[];for(let i=0;i<p;i++)for(const r of R)if((i*W+r)%p)V.push(i*W+r);R=V;W*=p;}
 const starts=[];for(let i=0;i<R.length;i++)if(R[i]+(i===0?W:0)-R[(i+R.length-1)%R.length]>G)starts.push(i);
 if(!starts.length)return {W,noBarrier:true};
 const map=new Map;
 for(let k=0;k<starts.length;k++){
  const a=starts[k], b=starts[(k+1)%starts.length]+(k===starts.length-1?R.length:0), n=b-a;
  const arr=Array.from({length:n},(_,j)=>R[(a+j)%R.length]+(a+j>=R.length?W:0)-R[a]),K=arr.join(",");
  if(!map.has(K))map.set(K,arr);
 }
 const all=[...map.values()].sort((a,b)=>b.length-a.length);return {W,len:R.length,comp:starts.length,max:all[0].length,large:all.slice(0,15).map(x=>x.length),all};
};
function solve(G,all){
 const P=[];for(let p=2;p<=all[0].length;p++)if(P.every(q=>p%q!==0))P.push(p);
 let best=[], scans=0, branches=0;const checked=new Set();
 function visit(S){
  if(S.length<=best.length)return;
  const a=S[0]; if(a)S=S.map(x=>x-a);
  const key=S.join(",");
  if(checked.has(key))return;
  checked.add(key);scans++;
  for(const p of P){
   if(p>S.length)break;
   const used=new Uint8Array(p);let count=0;for(const x of S){const r=x%p;if(!used[r]){used[r]=1;if(++count===p)break;}}
   if(count===p){
    branches++;const C=[];
    for(let r=0;r<p;r++){
     let B=[];for(const x of S)if(x%p!==r){
      if(B.length&&x-B.at(-1)>G){if(B.length>best.length)C.push(B);B=[];}
      B.push(x);
     }
     if(B.length>best.length)C.push(B);
    }
    C.sort((a,b)=>b.length-a.length);
    for(const Y of C)visit(Y);
    return;
   }
  }
  best=S;
 }
 for(const a of all){visit(a);if(a.length<=best.length)break;}
 return {G,len:best.length,span:best.at(-1),scans,branches,best};
}
const witness=[0,6,12,24,30,32,44,56,62,66,72,74,84,90,102,104,114,122,126,140,144,146,150,164,170,180,186,192,194,200,206,212,222,224,234,242,252,254,266,270,272,276,282,290,300,312,320,326,336,342,356,360,374,380,384,396,402,404,410,422,426,440,450,452,464,474,480,486,494,500,510,516,530,534,542,546,560,572,576,584,594,602,606,612,620,630,632,642,644,650,654,656,660,674,686,692,696,710,714,716,720,726,732,744,752,762,770,776,786,794,804,810,816,822,824,836,840,852,866,870,872,882,896,902,914,920,924,930,942,950,956,962,972,986,996,1004,1014,1020,1022,1026,1034,1040,1052,1056,1062,1070,1074,1082,1092,1104,1106,1110,1116,1124,1134,1136,1140,1152,1166,1176,1190,1194,1196,1200,1206,1220,1232,1242,1244,1256,1262,1266,1280,1286,1290,1292,1304,1314,1316,1320,1322,1326,1332,1334,1344,1356,1364,1370,1374,1382,1392,1400,1404,1410,1412,1416,1430,1440,1442,1446,1452,1460,1466,1470,1476,1482,1496,1500,1512,1514,1524,1526,1530,1532,1542,1544,1554,1566,1574,1580,1584,1586,1596,1602,1610,1620,1622,1634,1644,1650,1652,1656,1662,1664,1676,1682,1686,1694,1700,1704,1710,1712,1722,1734,1740,1742,1746,1752,1754,1764,1776,1784,1790];
const G=14;
const R=base(G,[2,3,5,7,11,13,17,19]);
if(R.W!==9699690||R.max!==340||R.comp!==30230)throw Error("base wheel");
if(witness.length!==253||witness.at(-1)!==1790||witness.some((x,i)=>i&&!(x>witness[i-1]&&x-witness[i-1]<=G)))throw Error("witness gaps");
function prime(p){for(let q=2;q*q<=p;q++)if(p%q===0)return false;return p>=2;}
for(let p=2;p<=witness.length;p++)if(prime(p)&&new Set(witness.map(x=>x%p)).size===p)throw Error("witness covers "+p);
const r=solve(G,R.all);
if(r.len!==253||r.span!==1790)throw Error("wheel optimum "+r.len);
// Direct small-prime exception scan, plus a larger actual-prime lower witness.
const sieve=new Uint8Array(10000001);
let prev=2, first=2, count=1, early=0, best={n:1,start:2,end:2}, closed=false;
for(let p=3;p<sieve.length;p+=2)if(!sieve[p]){
 if(p*p<sieve.length)for(let q=p*p;q<sieve.length;q+=2*p)sieve[q]=1;
 if(p-prev>G){if(first<=R.max)early=Math.max(early,count);first=p;count=0;if(first>R.max)closed=true;}
 prev=p;if(++count>best.n)best={n:count,start:first,end:p};
}
if(!closed||early!==99||best.n!==99||best.start!==2||best.end!==523)throw Error("actual prime replay");
console.log({baseCap:R.max,admissible:R.comp,wheelOptimum:r.len,witnessSpan:r.span,early,best});
