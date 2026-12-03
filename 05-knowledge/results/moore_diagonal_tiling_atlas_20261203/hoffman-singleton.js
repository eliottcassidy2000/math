function canon(A){
let best=null, mult=0, calls=0;
const score=A.map(row=>row.reduce((s,x)=>s+x,0));
const levels=[...new Set(score)].sort((a,b)=>a-b).map(x=>score.flatMap((y,i)=>x===y?[i]:[]));
function visit(P){
 calls++;
 for(;;){
  const Q=[];
  for(const c of P){
   const m=new Map();
   for(const u of c){const k=P.map(v=>String.fromCharCode(32+v.reduce((s,v)=>s+A[u][v],0))).join("");if(!m.has(k))m.set(k,[]);m.get(k).push(u);}
   for(const k of [...m.keys()].sort())Q.push(m.get(k));
  }
  if(Q.length===P.length)break;P=Q;
 }
 const c=P.findIndex(x=>x.length>1);
 if(c<0){const w=P.flat();let x="";for(let i=0;i<w.length;i++)for(let j=i+1;j<w.length;j++)x+=A[w[i]][w[j]];
  if(best===null||x<best){best=x;mult=1;}else if(x===best)mult++;return;
 }
 for(const u of P[c])visit(P.slice(0,c).concat([[u],P[c].filter(v=>v!==u)],P.slice(c+1)));
}
visit(levels);
return {best,mult,calls,score:score.slice().sort((a,b)=>a-b).join(",")};
}

const M=50,I=Array.from({length:5},(_,i)=>i), mod=x=>((x%5)+5)%5;
function edge(u,v){
 let a=u>=25,b=v>=25,i=Math.floor(u%25/5),j=Math.floor(v%25/5),x=u%5,y=v%5;
 if(a===b)return i===j&&(a?[2,3]:[1,4]).includes(mod(x-y));
 if(a)[i,j,x,y]=[j,i,y,x];
 return mod(y-x-i*j)===0;
}
const graph=Array.from({length:M},(_,i)=>Array.from({length:M},(_,j)=>edge(i,j)));
function lifting(o){
 const A=Array.from({length:M+1},(_,i)=>Array.from({length:M+1},(_,j)=>+(i<j)));
 for(let i=0;i<M;i++)for(let j=i+1;j<M;j++)if(graph[o[i]][o[j]]){A[i][j+1]=0;A[j+1][i]=1;}
 return A;
}
function ps(L){return L.length===0?[[]]:L.flatMap(v=>ps(L.filter(w=>w!==v)).map(r=>[v,...r]));}

{
const orders=ps(I), labels=new Set(), scores=new Set();const iso=new Map();
for(const A of orders)for(const B of orders){
 const order=A.flatMap(i=>I.map(j=>5*i+j)).concat(B.flatMap(i=>I.map(j=>25+5*i+j)));
 const v=lifting(order), key=v.map((row,i)=>row.slice(i+1).join("")).join("");
 if(labels.has(key))continue;labels.add(key);
 const c=canon(v);scores.add(c.score);
 iso.set(c.best,(iso.get(c.best)??0)+1);
}
const h={};for(const n of iso.values())h[n]=(h[n]??0)+1;
console.log({orderFamily:orders.length**2,boards:labels.size,iso:iso.size,scores:scores.size,h});

if(labels.size!==3600||iso.size!==3600||scores.size!==1)throw Error("Hoffman Singleton slice");

}
{

function compatible(A,d,limit){
 const n=A.length-1, D=A.map(row=>row.reduce((s,a)=>s+a,0)), used=new Uint8Array(n+1), path=[];
 const adj=Array.from({length:n},()=>new Uint8Array(n)), degree=new Uint8Array(n);
 let seen=0,good=0,reached=false;
 function visit(req){
  if(reached)return;
  if(++seen>limit){reached=true;return;}
  const k=path.length;
  if(k===n+1){if(degree.every(v=>v===d))good++;return;}
  for(let v=0;v<=n;v++){
   if(used[v]||(k&&!A[path[k-1]][v])||(!k&&D[v]!==n-d)||(k===n&&D[v]!==d))continue;
   const N=[];
   if(k)for(let i=0;i<k-1;i++)if(A[v][path[i]])N.push(i);
   if(k&&N.length!==req)continue;
   const nxt=D[v]-n+k+d-N.length;
   if(k<n&&(nxt<Math.max(0,d-(n-1-k))||nxt>Math.min(k,d)))continue;
   let ok=true;
   for(let i=0;i<N.length&&ok;i++){
    const u=N[i];if(degree[u]>=d){ok=false;break;}
    for(let j=i+1;j<N.length&&ok;j++){
     const w=N[j];if(adj[u][w]){ok=false;break;}
     for(let z=0;z<k-1;z++)if(adj[u][z]&&adj[w][z]){ok=false;break;}
    }
   }
   if(!ok)continue;
   if(k){for(const u of N){adj[k-1][u]=adj[u][k-1]=1;degree[u]++;}degree[k-1]=N.length;}
   path.push(v);used[v]=1;visit(nxt);used[v]=0;path.pop();
   if(k){for(const u of N){adj[k-1][u]=adj[u][k-1]=0;degree[u]--;}degree[k-1]=0;}
   if(reached)return;
  }
 }
 visit(0);
 return {seen,good,reached};
}

const orders=ps(I), labels=new Set(), histogram={}, auto={}, ah={};let max=0,sum=0,total=0,stopped=0;let witness=null;
for(const A of orders)for(const B of orders){
 const order=A.flatMap(i=>I.map(j=>5*i+j)).concat(B.flatMap(i=>I.map(j=>25+5*i+j)));
 const v=lifting(order), key=v.map((row,i)=>row.slice(i+1).join("")).join("");
 if(labels.has(key))continue;labels.add(key);
 const {seen,good,reached}=compatible(v,7,200000);
 const c=canon(v);auto[c.mult]=(auto[c.mult]??0)+1;
 if(reached){stopped++;continue;}
 if(good===0||good%c.mult!==0)throw Error("unexpected Moore count");
 if(!witness||good>witness.good)witness={A,B,good,seen};
 const g=good/c.mult;histogram[g]=(histogram[g]??0)+1;
 max=Math.max(max,seen);sum+=seen;total+=g;
}
console.log({labels:labels.size,auto,stopped,max,sum,total,histogram,witness});

if(labels.size!==3600||auto[1]!==3600||stopped||max!==334||histogram[2]!==3600||total!==7200)throw Error("Hoffman Singleton full fibres");

}
