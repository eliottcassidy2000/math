'use strict';

function effective(n,p,E,es){
 let C=[null];for(let k=1;k<=E+1;k++){const g=Array.from({length:n},()=>[]);for(const[u,v,s,e]of es)if(e>=k){g[u].push([v,s]);g[v].push([u,s]);}
 const seen=Array(n), comp=Array(n), bad=[];
 for(let i=0;i<n;i++)if(!seen[i]){let q=[i];seen[i]=1;comp[i]=i;
 for(const u of q)for(const[v,s]of g[u]){if(!seen[v]){seen[v]=seen[u]*s;comp[v]=i;q.push(v);}else if(seen[v]!==seen[u]*s)bad[i]=true;}}
 C.push({comp,bad});}
 let J=0;
 for(let k=1;k<=E;k++){
 const here=new Set(C[k].comp);
 if(p===2){const used=new Set();for(let u=0;u<n;u++)if(C[k+1].bad[C[k+1].comp[u]])used.add(C[k].comp[u]);J+=here.size-used.size;}
 else J+=[...here].filter(i=>!C[k].bad[i]).length;
 }
 return p**J;
}
function brute(n,p,E,es){const m=p**E,K=m**n;let count=0;for(let a=0;a<K;a++){let b=a, x=[];for(let j=0;j<n;j++){x.push(b%m);b=Math.floor(b/m);}if(es.every(([u,v,s,e])=>(x[v]-s*x[u])%(p**e)===0))count++;}return count;}
let s=82234;function rand(n){s=(Math.imul(s,1664525)+1013904223)>>>0;return Math.floor(s/2**32*n);}
for(let t=0;t<4500;t++){const n=1+rand(3),p=[2,3,5][rand(3)],E=1+rand(2),es=Array.from({length:rand(10)},()=>[rand(n),rand(n),1-2*rand(2),1+rand(E)]);if(effective(n,p,E,es)!==brute(n,p,E,es))throw Error(JSON.stringify({n,p,E,es}));}
console.log('4500 exact agreements across p=2,3,5');