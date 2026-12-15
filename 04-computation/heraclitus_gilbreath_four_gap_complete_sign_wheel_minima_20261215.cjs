'use strict';

function inspect(w){let x=w,s='';while(x.length>1){let y=x.slice(1).map((v,i)=>v-x[i]);s+=y.map(v=>v>0?'+':v<0?'-':'0').join('')+'/';x=y.map(Math.abs)}return [s,x[0]];}
function bound(m,lim){const R=Array.from({length:m},(_,i)=>i).filter(i=>{let a=i,b=m;while(b)[a,b]=[b,a%b];return a===1;}),Z=Array.from({length:lim+1},()=>new Map), stats={tested:0,admitted:0};
for(let a=2;a<=lim-6;a+=2)for(let b=2;b<=lim-a-4;b+=2)for(let c=2;c<=lim-a-b-2;c+=2)for(let d=2;d<=lim-a-b-c;d+=2){
 const w=[a,b,c,d],p=Math.max(a,b,c,d),idx=w.indexOf(p),h=a+b+c+d;if(w.indexOf(p,idx+1)>=0)continue;
 const residues=w.map(x=>x%m);if(!w.some((x,i)=>w.some((y,j)=>j<i&&x!==y&&residues[i]===residues[j])))continue;stats.tested++;
 const r=R.filter(x=>[a,a+b,a+b+c,h].every(t=>R.includes((x+t)%m)));if(!r.length)continue;stats.admitted++;
 const [s,y]=inspect(w),key=[residues,w.slice().sort((a,b)=>a-b),idx,s].join('|');
 const C=Z[h].get(key)||[[],[]];C[+(y>4)].push({w,y,r});Z[h].set(key,C);
}
let ans=[];for(let h=8;h<=lim;h+=2){const W=[...Z[h].values()].filter(v=>v[0].length&&v[1].length);if(W.length){ans={h,count:W.length,W};break;}}return {m,stats,ans};}

const X=[bound(6,62),bound(10,78),bound(30,206)];
if(X.map(x=>x.ans.h).join()!=='62,78,206'||!X.every(x=>x.ans.count===2))throw Error('wheel minima');
const actual=[
 {m:6,p:[[32717,32719,32749,32771,32779],[300239,300247,300277,300299,300301]],y:[14,2]},
 {m:10,p:[[553277,553279,553309,553351,553363],[2450207,2450219,2450249,2450291,2450293]],y:[2,22]},
];
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
for(const {m,p,y} of actual){
 const reports=p.map((P,i)=>{
  const ps=[];for(let q=P[0];q<=P.at(-1);q++)if(prime(q))ps.push(q);
  if(String(ps)!==String(P))throw Error('not consecutive');
  const w=P.slice(1).map((x,i)=>x-P[i]),[s,h]=inspect(w),k=w.indexOf(Math.max(...w));
  if(h!==y[i])throw Error('apex');
  return [P.map(x=>x%m),w.sort((x,y)=>x-y),k,s];
 });if(JSON.stringify(reports[0])!==JSON.stringify(reports[1]))throw Error('reports differ');
}
console.log(X);
