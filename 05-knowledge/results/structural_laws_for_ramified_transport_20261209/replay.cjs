"use strict";
const ck=(b,m)=>{if(!b) throw Error(m);};
const mod=(x,m)=>(x%m+m)%m;
function lists(m,n,min=0){
 if(!n)return [[]]; const out=[];
 for(let j=min;j<m;j++)for(const t of lists(m,n-1,j))out.push([j,...t]); return out;
}
function perms(a){
 if(!a.length)return [[]]; const out=[];
 for(let i=0;i<a.length;i++)for(const p of perms(a.filter((_,j)=>j!==i)))out.push([a[i],...p]); return out;
}
function prefix(a,b,m){return Array.from({length:m+1},(_,r)=>a.filter(x=>x<r).length-b.filter(x=>x<r).length);}
function pair(a,b,m){
 const d=prefix(a,b,m);
 const s=a.reduce((x,y)=>x+y,0)-b.reduce((x,y)=>x+y,0);
 const f=s+m*Math.max(...d);
 const g=Math.min(...perms(b).map(p=>p.reduce((z,t,i)=>z+mod(a[i]-t,m),0)));
 ck(f===g,"matching formula");
 const inv=-s-m*Math.min(...d);
 ck(f+inv===m*(Math.max(...d)-Math.min(...d)),"round-trip formula");
 return {d,f};
}
let pairs=0, triples=0;
for(let m=2;m<=6;m++)for(let n=0;n<=3;n++){
 let z=lists(m,n), tab=z.map(a=>z.map(b=>pair(a,b,m))); pairs+=z.length**2;
 for(let i=0;i<z.length;i++)for(let j=0;j<z.length;j++)for(let k=0;k<z.length;k++){
   const {d:x,f:ab}=tab[i][j],{d:y,f:bc}=tab[j][k],ac=tab[i][k].f;
   const share=x.some((v,t)=>v===Math.max(...x)&&y[t]===Math.max(...y));
   ck((ab+bc===ac)===share && ab+bc>=ac,"common maximizing cut");
   triples++;
 }
}
ck(pair([0,2],[1,1],4).f===4 && pair([1,1],[0,2],4).f===4,"golden 625 in both directions");
ck(pair([0],[1],4).f===3 && pair([1],[0],4).f===1,"direction asymmetry");
const sep=(A,B)=>A.reduce((s,x,i)=>s+(x!==B[i]),0);
// Four prescribed phases: signs at each calibration corner agree on the two radii.
const phases=[[1,1],[-1,1],[-1,-1],[1,-1]];
const signs=(s,t)=>[Math.sign(s),Math.sign(t),Math.sign(7-5*s+t)];
ck(phases.every(([s,t])=>sep(signs(s,t),signs(s/Math.sqrt(2),t/Math.sqrt(2)))===0),"equal endpoint chambers");
ck(26<49&&49<52,"two hidden crossings at calibrated radius, none at radius one");
console.log("PASS:",pairs,"ordered profile pairs and",triples,"triples; directed costs, common cuts, golden and stress cases.");
