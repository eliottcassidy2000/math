// node alternating_probe_obstructions_20261211.js
'use strict';
function choose(n,k){if(k<0||k>n)return 0;let x=1;for(let i=1;i<=k;i++)x=x*(n+1-i)/i;return x;}
const triples=n=>{const out=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)out.push((1<<i)|(1<<j)|(1<<k));return out;};
function connected(n,edges){
 if(!edges.length)return n===1;
 let a=edges[0],b;
 do{b=a;for(const t of edges)if(t&a)a|=t;}while(a!==b);
 return a===(1<<n)-1;
}
let checkedFamilies=0, extrema=[];
for(let n=5;n<=7;n++){
 const e=triples(n),l=n-2,selected=[];let extremal=0;
 function rec(j){
  if(selected.length===l){
   checkedFamilies++;
   if(connected(n,selected)&&selected.every((_,i)=>!connected(n,selected.filter((_,k)=>k!==i))))extremal++;
   return;
  }
  for(let i=j;i<=e.length-l+selected.length;i++){selected.push(e[i]);rec(i+1);selected.pop();}
 }
 rec(0);
 if(extremal!==choose(n,2))throw Error([n,extremal]);
 extrema.push(extremal);
}
let coveredBlind=[];
for(let n of [6,7,8]){
 const es=triples(n);let total=0;
 for(const a of es)for(const b of es)for(const c of es)
   if((a|b|c)===(1<<n)-1&&!connected(n,[a,b,c]))total++;
 const want=choose(n,3)*(n===6?3:n===7?36:90);
 if(total!==want)throw Error([n,total,want]);
 coveredBlind.push(total);
}
console.log({checkedFamilies,extrema,coveredBlind});
