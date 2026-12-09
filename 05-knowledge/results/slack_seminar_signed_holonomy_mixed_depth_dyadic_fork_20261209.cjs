'use strict';

function solver(n,edges,E){const arcs=edges.flatMap(([u,v,sg,c,e])=>[[-1],[1]].map(([s])=>[2*u+(s*sg<0?1:0),2*v+(s<0?1:0),s*c,e]));const m=2*n,z=Array(m).fill(null),tree=Array.from({length:m},()=>[]);function dsu(){let P=Array.from({length:m},(_,i)=>i);const f=i=>P[i]===i?i:(P[i]=f(P[i]));return [f,(a,b)=>{if(f(a)===f(b))return false;P[f(a)]=f(b);return true;}];}let [f,j]=dsu();arcs.sort((a,b)=>b[3]-a[3]);for(const[u,v,c,e]of arcs)if(j(u,v)){tree[u].push([v,c]);tree[v].push([u,-c]);}for(let a=0;a<m;a++)if(z[a]===null){z[a]=0;const q=[a];for(const u of q)for(const [v,c]of tree[u])if(z[v]===null){z[v]=z[u]+c;q.push(v);}}for(const[u,v,c,e] of arcs)if((z[v]-z[u]-c)%(1<<e))return false;
 const C=z.map((x,i)=>-x-z[i^1]), comps=[null];
 for(let k=1;k<=E;k++){let [f,j]=dsu();for(const[u,v,c,e]of arcs)if(e>=k)j(u,v);comps.push(C.map((_,i)=>f(i)));}
 for(let i=0;i<m;i++)if(comps[1][i]===comps[1][i^1]&&(C[i]&1))return false;
 for(let k=1;k<E;k++){const map=new Map();for(let i=0;i<m;i++)if(comps[k+1][i]===comps[k+1][i^1]){const x=comps[k][i],v=(C[i]>>k)&1;if(map.has(x)&&map.get(x)!==v)return false;map.set(x,v);}}
 return true;}
function brute(n,E,es){const p=1<<E,K=p**n;for(let a=0;a<K;a++){let b=a, x=[];for(let j=0;j<n;j++){x.push(b%p);b=Math.floor(b/p);}if(es.every(([u,v,s,c,e])=>(x[v]-s*x[u]-c)%(1<<e)===0))return true;}return false;}
let s=71234;function rand(n){s=(Math.imul(s,1664525)+1013904223)>>>0;return Math.floor(s/2**32*n);}
for(let t=0;t<7000;t++){const n=1+rand(4),E=1+rand(3),es=Array.from({length:rand(12)},()=>[rand(n),rand(n),1-2*rand(2),rand(16)-8,1+rand(E)]);if(solver(n,es,E)!==brute(n,E,es))throw Error(JSON.stringify({n,E,es}));}
console.log('7000 exact random/brute agreements');