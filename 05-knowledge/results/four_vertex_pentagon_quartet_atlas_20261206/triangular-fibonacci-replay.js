"use strict";
const assert=x=>{if(!x)throw Error("check failed")};
const C=n=>n*(n-1)/2;
function roots(a,b){const s=a+b,p=a*b,B=2*p-2*s+1,D=B*B-4*s*(s-1); if(D<0)return[];const d=Math.sqrt(D);return [...new Set([(B-d)/2,(B+d)/2])].filter(x=>Number.isInteger(x)&&x>0);}
const f=[1,1];for(let i=1;i<14;i++)f.push(f[i]+f[i-1]);
const hits=[];for(let i=0;i+1<f.length;i++) for(const r of roots(f[i],f[i+1]))hits.push([f[i],f[i+1],r,C(f[i]+f[i+1]+r)]);
assert(JSON.stringify(hits)==="[[3,5,7,105],[3,5,8,120],[5,8,3,120],[5,8,52,2080]]");
assert(2*105===C(21)&&105+120===15**2&&120-105===15);
assert(41**2+840**2===841**2&&119**2+120**2===169**2);
const crt=new Set();for(let k=0;k<840;k++)crt.add((k%105)+","+(k%120));assert(crt.size===840);
for(let a=0;a<105;a++)for(let b=0;b<120;b++)assert(crt.has(a+","+b)===(a%15===b%15));
if(typeof console!=="undefined")console.log(JSON.stringify(hits));
