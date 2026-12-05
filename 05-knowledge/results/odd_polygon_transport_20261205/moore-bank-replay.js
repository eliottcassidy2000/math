"use strict";
const assert=(x,msg)=>{if(!x)throw Error(msg)};
function graph(n,edges){const a=Array.from({length:n},()=>new Set());for(const [u,v] of edges){a[u].add(v);a[v].add(u)}return a}
function pet(){const pairs=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)pairs.push([i,j]);return graph(10,pairs.flatMap((a,i)=>pairs.flatMap((b,j)=>j>i&&b.every(x=>!a.includes(x))?[[i,j]]:[])))}
function hs(){const e=[];for(let i=0;i<5;i++)for(let j=0;j<5;j++){e.push([5*i+j,5*i+(j+1)%5],[25+5*i+j,25+5*i+(j+2)%5]);for(let k=0;k<5;k++)e.push([5*i+j,25+5*k+(i*k+j)%5]);}return graph(50,e)}
const id=n=>Array.from({length:n},(_,i)=>i), inv=p=>{let a=[];p.forEach((x,i)=>a[x]=i);return a}, comp=(p,q)=>q.map(x=>p[x]), isshort=p=>p.every((x,i)=>p[x]===i);
function cycleType(p){const seen=new Set(),a=[];for(let i=0;i<p.length;i++)if(!seen.has(i)){let k=0,x=i;while(!seen.has(x)){seen.add(x);x=p[x];k++}a.push(k)}return a.sort((a,b)=>a-b).join("+")}
function analyze(g){const H={},types={};let clique=0;for(let r=0;r<g.length;r++){const bs=[...g[r]].map(v=>[...g[v]].filter(w=>w!==r));const d=bs.length,n=d-1;for(let i=0;i<d;i++)for(let j=i+1;j<d;j++){
 const paths=[id(n)];
 const M=(from,to)=>bs[from].map(v=>{const a=bs[to].map((x,k)=>g[v].has(x)?k:-1).filter(x=>x>=0);assert(a.length===1,"not a matching");return a[0]});
 const D=inv(M(i,j));for(let k=0;k<d;k++)if(k!==i&&k!==j)paths.push(comp(D,comp(M(k,j),M(i,k))));
 for(let i=0;i<n;i++)assert(new Set(paths.map(p=>p[i])).size===n,"not sharp");
 let t=0,s=0;
 for(let u=1;u<n;u++)for(let v=0;v<u;v++){const p=comp(inv(paths[v]),paths[u]);assert(p.every((x,i)=>x!==i),"fixed point");if(!isshort(p)){if(v===0)t++;else s++;}const key=(v===0?"T ":"S ")+cycleType(p);types[key]=(types[key]??0)+1}
 for(let a=1;a<(1<<n);a++){const ids=id(n).filter(v=>a>>v&1);if(ids.length>clique&&ids.every((u,i)=>ids.slice(i+1).every(v=>isshort(comp(inv(paths[u]),paths[v])))))clique=ids.length}
 H[t+","+s]=(H[t+","+s]??0)+1;
 }}return {counts:H,types,clique};}
const results={Petersen:analyze(pet()),HoffmanSingleton:analyze(hs())};
assert(Object.values(results.Petersen.counts).reduce((a,b)=>a+b,0)===30,"Petersen banks");
assert(Object.values(results.HoffmanSingleton.counts).reduce((a,b)=>a+b,0)===1050,"Hoffman Singleton banks");
assert(results.HoffmanSingleton.clique<=2,"six-address clique bound");
function roundRobin(n){const m=n-1;return Array.from({length:m},(_,t)=>Array.from({length:n},(_,x)=>x===m?t:x===t?m:(2*t-x+2*m)%m))}
const rr=roundRobin(56);
assert(id(56).every(x=>new Set([x,...rr.map(p=>p[x])]).size===56),"round-robin sharpness");
assert(rr.every(isshort),"round-robin triangle involutions");
let rcount=0;for(let i=0;i<55;i++)for(let j=0;j<i;j++)if(!isshort(comp(rr[i],rr[j])))rcount++;
assert(rcount===1485,"round-robin square count");
results.roundRobin56={triangleDefects:0,squareDefects:rcount};
const local=7*(7*6/2)+6*5/2, global=57*56/2*local/2;
assert(local===162&&global===129276,"Turán counts");
results.turan={local,global};
console.log(JSON.stringify(results,null,2));
