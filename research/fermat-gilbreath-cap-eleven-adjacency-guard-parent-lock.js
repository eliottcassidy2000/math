#!/usr/bin/env node
'use strict';
// Two independently verified cap-eleven guards through 307, normalized to
// "offset a is killed when x == a (mod p)".
// A: https://github.com/eliottcassidy2000/math/blob/92e80f76293467111a54004f7da8c596eda3b8fe/research/nemenyi-gilbreath-cap-eleven-adjacency-guard-307.md
// B: https://github.com/eliottcassidy2000/math/blob/31a13968257d88da6e270ff363f153816314d328/research/cauchy-gilbreath-cap-eleven-adjacency-guard-281-to-307.md
// Exact RESTRICTED statement: allowing only parent phases gives exactly two guards
// through 307. Through 293, even allowing arbitrary phases at any two primes fails.
// It does not give a lower bound on the unrestricted cutoff.
const z=[0,20,42,56,62,66,68,90,98,108,116,138,140,150,168,188,206,210,228,248,270,278,300,320,338,348,350,366,380,396,398,408,410,432,440,462,476,482,486,492,506,528,536,558,578,600,608,630,650,668,678,696,716,738,746,768,788,810,812,822,830,852,860,870,878,900,902,912,920,942,956,962,966,968,990,992,996,1008,1028,1050,1052,1068,1070,1092,1106,1122,1136,1158,1160,1182,1190,1200,1208,1230,1232,1242,1250,1272,1286,1308,1316,1326,1328,1350,1370,1388,1392,1410,1430,1442,1446,1448,1470,1472,1476,1482,1496,1518,1526,1536,1538,1560,1580,1602,1616,1622,1626,1628,1650,1652,1662,1680,1700,1718,1722,1740,1760,1778,1788,1806,1826];
const A=[[3,1],[5,4],[7,1],[11,4],[13,9],[17,12],[19,10],[23,14],[29,15],[31,18],[37,7],[41,28],[43,24],[47,45],[53,40],[59,58],[61,2],[67,11],[71,12],[73,18],[79,69],[83,9],[89,36],[97,35],[101,55],[103,16],[107,60],[109,61],[113,48],[127,115],[131,28],[137,35],[139,38],[149,128],[151,30],[157,102],[163,10],[167,3],[173,72],[179,100],[181,40],[191,102],[193,75],[197,167],[199,190],[211,96],[223,59],[227,9],[229,133],[233,166],[239,103],[241,61],[251,44],[257,15],[263,240],[269,122],[271,32],[277,271],[281,274],[283,6],[293,214],[307,99]];
const B=[[3,1],[5,4],[7,1],[11,4],[13,9],[17,12],[19,10],[23,14],[29,15],[31,18],[37,7],[41,28],[43,24],[47,45],[53,50],[59,58],[61,2],[67,12],[71,70],[73,72],[79,75],[83,23],[89,36],[97,6],[101,54],[103,19],[107,97],[109,38],[113,81],[127,35],[131,28],[137,35],[139,4],[149,128],[151,2],[157,149],[163,76],[167,132],[173,171],[179,79],[181,115],[191,118],[193,75],[197,135],[199,65],[211,96],[223,94],[227,222],[229,133],[233,3],[239,103],[241,85],[251,242],[257,32],[263,240],[269,220],[271,30],[277,64],[281,274],[283,197],[293,170],[307,252]];
const P=A.map(([p])=>p);
const prime=p=>p>1&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
const holes=Array.from({length:912},(_,i)=>2*i+2).filter(x=>!z.includes(x));
for(const G of [A,B])if(z.length!==141||holes.length!==773||
 G.length!==62||G.some(([p,a],i)=>p!==P[i]||!prime(p)||z.some(x=>x%p===a))||
 holes.some(h=>G.every(([p,a])=>h%p!==a))) throw Error('parent certificate');
const U=A.flatMap(([p,a],i)=>a!==B[i][1]?[p]:[]);
const g=A.map(([p,a],i)=>[p,a,B[i][1]]);
const H=holes.filter(h=>A.filter(([p])=>p<=47).every(([p,a])=>h%p!==a));
for(const [p,a,b] of g.filter(([p])=>p<=47))
 if(a!==b||Array.from({length:p},(_,r)=>r).filter(r=>z.every(x=>x%p!==r)).length!==1)
 throw Error('forced initial wheel');
const id=p=>U.indexOf(p)+1;
function code(cut){return H.map(h=>g.flatMap(([p,a,b])=>p>cut?[]:
 h%p===a?(a===b?[[p,0]]:[[p,-id(p)]]):h%p===b?[[p,id(p)]]:[]));}
const cs=code(307).map(C=>C.map(([,l])=>l)).filter(C=>!C.includes(0));
const arcs=cs.filter(C=>C.length===2&&C[0]*C[1]<0)
 .map(C=>[-C.find(l=>l<0),C.find(l=>l>0)]);
function reach(reverse){const Q=[1],S=new Set(Q);
 for(const p of Q)for(const [a,b] of arcs){const [u,v]=reverse?[b,a]:[a,b];if(u===p&&!S.has(v)){S.add(v);Q.push(v);}}
 return S.size;}
if(U.length!==36||H.length!==122||cs.length!==86||arcs.length!==84||
 reach(false)!==36||reach(true)!==36)throw Error('307 implication connectivity');
// A binary mixed clause (-i or +j) is the implication i => j.
// Strong connectivity forces the 36 binary choices to agree. Both endpoints work.
// This leaves exactly two complementary guards in the whole parental product.
const C=code(293), core=[[1020,[id(181)]],[402,[-id(181),id(163)]],
 [1640,[-id(163),id(53)]],[252,[-id(53)]]];
const sorted=L=>[...L].sort((a,b)=>a-b).join(',');
for(const [h,L] of core)
 if(sorted(C[H.indexOf(h)].map(([,l])=>l))!==sorted(L))throw Error('four-hole obstruction');
function sat(rows,S){while(1){let changed=false;
 for(const L of rows){let c=0,k=0;for(const l of L){const s=S[Math.abs(l)];if(s===Math.sign(l)){c=-1;break;}
 if(!s){k=l;c++;}}if(c===0)return false;if(c===1){S[Math.abs(k)]=Math.sign(k);changed=true;}}
 if(!changed)break;}
 const l=rows.find(L=>!L.some(l=>S[Math.abs(l)]===Math.sign(l)))?.find(l=>!S[Math.abs(l)]);
 if(l===undefined)return true;
 const T=S.slice();S[Math.abs(l)]=1;T[Math.abs(l)]=-1;return sat(rows,S)||sat(rows,T);
}
function test(fixes){const cs=[];for(let i=0;i<H.length;i++){if(fixes.some(([p,r])=>H[i]%p===r))continue;
 const L=C[i].filter(([p])=>fixes.every(([q])=>p!==q)).map(([,l])=>l);
 if(L.includes(0))continue;if(!L.length)return false;cs.push(L);}
 return sat(cs,new Int8Array(U.length+1));}
const candidates=g.filter(([p])=>p>47&&p<=293).flatMap(([p,a,b])=>
 [...new Set(H.map(h=>h%p))].filter(r=>r!==a&&r!==b&&z.every(x=>x%p!==r)).map(r=>[p,r]));
// A nonparent phase that hits no residual hole can only lose coverage;
// reverting it to a parent cannot hurt. At least one new phase must directly
// cover a named core hole: merely removing literals cannot resolve the conflict.
const active=candidates.filter(([p,r])=>core.some(([h])=>h%p===r));
if(candidates.length!==1955||active.length!==79||test([]))throw Error('baseline');
for(const x of active)if(test([x]))throw Error('one edit succeeded');
let tested=0;
for(const x of active)for(const y of candidates)if(x[0]!==y[0]){
 tested++;if(test([x,y]))throw Error('two edits succeeded');
}
if(tested!==150125)throw Error('search count');
console.log({parentalGuards:2,lockedChangedPrimes:U.length,residualHoles:H.length,
 implicationEdges:arcs.length,active:candidates.length,coreActive:active.length,twoEditOrderedTests:tested});
