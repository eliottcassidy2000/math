'use strict';

const assert=(x,s)=>{if(!x)throw Error(s)};
const v=Array.from({length:5},(_,i)=>i),pairs=v.flatMap(i=>v.filter(j=>j>i).map(j=>[i,j]));
const mod=x=>((x%5)+5)%5;
function graph(n,f){return Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>i!==j&&f(i,j)));}
const pet=graph(10,(i,j)=>!pairs[i].some(k=>pairs[j].includes(k)));
const hs=graph(50,(u,v)=>{let a=u>=25,b=v>=25,i=Math.floor(u%25/5),j=Math.floor(v%25/5),x=u%5,y=v%5;if(a===b)return i===j&&(a?[2,3]:[1,4]).includes(mod(x-y));if(a)[i,j,x,y]=[j,i,y,x];return mod(y-x-i*j)===0;});

function solve(G,u,v,L,a){
 const n=G.length, nn=G.map(row=>row.flatMap((b,j)=>b?[j]:[])),m=L.length,C=[u,v], want=new Set([u,v,...L]);
 const dist=(x,y,lim)=>{
 let Q=[x],seen=new Set([x]);for(let d=1;d<=lim;d++){let P=[];for(const z of Q)for(const k of nn[z]){if(k===y)return d;if(!seen.has(k)){seen.add(k);P.push(k);}}Q=P;}
 return lim+1;};
 const masks=L.map(x=>(dist(u,x,3)>3?1:0)|(dist(v,x,3)>3?2:0));
 if(masks.includes(0))return {count:0,example:null};
 const arcs=L.map(()=>[]);
 for(let i=0;i<m;i++)for(let j=i+1;j<m;j++){
  const x=L[i],y=L[j],dd=dist(x,y,2);
  if(G[u][v]&&G[x][y])return {count:0,example:null};
  if((G[v][x]&&G[u][y]&&(masks[i]&1)&&(masks[j]&2))||(G[u][x]&&G[v][y]&&(masks[i]&2)&&(masks[j]&1)))return {count:0,example:null};
  if(dd<=2){arcs[i].push(j);arcs[j].push(i);}
 }
 const colors=new Int8Array(m);colors.fill(-1);let choices=[];
 for(let i=0;i<m;i++)if(colors[i]<0){
  const q=[i];colors[i]=0;for(let p=0;p<q.length;p++)for(const j of arcs[q[p]]){
   if(colors[j]<0){colors[j]=1-colors[q[p]];q.push(j);}
   else if(colors[j]===colors[q[p]])return {count:0,example:null};
  }
  const c=[];
  for(let o=0;o<2;o++)if(q.every(j=>(masks[j]&(1<<(o^colors[j])))!==0)){const bits=q.map(j=>[j,o^colors[j]]);c.push([bits.filter(([,z])=>z===0).length,bits]);}
  if(!c.length)return {count:0,example:null};choices.push(c);
 }
 let dp=new Map([[0,{count:1,example:[]}]]);
 for(const ch of choices){const nd=new Map();for(const [w,old] of dp)for(const [x,bits] of ch){if(w+x>a)continue;let j=nd.get(w+x);if(j)j.count+=old.count;else nd.set(w+x,{count:old.count,example:old.example.concat(bits)});}dp=nd;}
 return dp.get(a)??{count:0,example:null};
}
function verify(A,d){for(let i=0;i<A.length;i++){if(A[i].filter(Boolean).length!==d)throw Error("degree");for(let j=i+1;j<A.length;j++)if(A[i].filter((x,k)=>x&&A[j][k]).length!==+!A[i][j])throw Error("not Moore");}}
function check(A,E,u,v,L,a){
 const B=A.map(row=>row.slice());for(const [x,y] of E)B[x][y]=B[y][x]=false;
 const w=solve(B,u,v,L,a);
 assert(w.count>=1,"missed known completion");
 for(const [i,o] of w.example){const x=L[i],y=o?v:u;B[x][y]=B[y][x]=true;}
 verify(B,A[0].filter(Boolean).length);
 return w.count;
}
function exhaustive(A){
 const n=A.length, es=A.flatMap((row,i)=>row.flatMap((b,j)=>b&&i<j?[[i,j]]:[])), hist={};
 for(let i=0;i<es.length;i++)for(let j=i+1;j<es.length;j++){
 const e=es[i],f=es[j];if(e.some(x=>f.includes(x)))continue;
 for(let a=0;a<2;a++)for(let b=0;b<2;b++){
  const s=check(A,[e,f],e[a],f[b],[e[1-a],f[1-b]],1);hist[s]=(hist[s]??0)+1;
 }
 }
 return {n,orientations:hist};
}
function sampled(A,m,draws){
 let state=0x27670307;const next=n=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return state%n;};
 const n=A.length, nn=A.map(row=>row.flatMap((b,j)=>b?[j]:[]));const hist={};let k=0;
 while(k<draws){
 let u=next(n),v=next(n);if(u===v)continue;
 const c=[...nn[u].filter(x=>x!==v).map(x=>[0,x]),...nn[v].filter(x=>x!==u).map(x=>[1,x])];
 for(let i=c.length-1;i>0;i--){let j=next(i+1);[c[i],c[j]]=[c[j],c[i]];}
 const L=[],E=[];let a=0;
 for(const [o,x] of c){if(L.includes(x))continue;L.push(x);E.push([o?v:u,x]);a+=1-o;if(L.length===m)break;}
 if(L.length!==m||a===0||a===m)continue;
 const r=check(A,E,u,v,L,a);hist[r]=(hist[r]??0)+1;k++;
 }
 return {n,m,hist};
}

function solveFull(G,u,v,L,a){
 const out=[];const one=solve(G,u,v,L,a);
 if(one.count)out.push({count:one.count,special:[]});
 if(a&&L.length-a&&!G[u][v]){
  for(let i=0;i<L.length;i++)for(let j=i+1;j<L.length;j++){
   const x=L[i],y=L[j],B=G.map(r=>r.slice());if(B[x][y])continue;
   const safe=(a,b)=>{
    if(B[a][b])return false;
    for(let p=0;p<B.length;p++)if(B[a][p]){
     if(B[p][b])return false;
     for(let q=0;q<B.length;q++)if(B[p][q]&&B[q][b])return false;
    }
    return true;
   };
   if(!safe(u,v))continue;B[u][v]=B[v][u]=true;
   if(!safe(x,y))continue;B[x][y]=B[y][x]=true;
   const w=solve(B,u,v,L.filter(z=>z!==x&&z!==y),a-1);
   if(w.count)out.push({count:w.count,special:[u,v,x,y]});
  }
 }
 return out;
}
const eg=hs.flatMap((r,i)=>r.flatMap((b,j)=>b&&i<j?[[i,j]]:[]));let E1=eg[0],E2=eg.find(e=>e.every(v=>!E1.includes(v)));
const G=hs.map(r=>r.slice());for(const [u,v] of [E1,E2])G[u][v]=G[v][u]=false;
assert(solveFull(G,E1[0],E2[0],[E1[1],E2[1]],1).every(x=>!x.special.length),"ordinary centers");
const exc=solveFull(G,E1[0],E1[1],E2,1);
assert(exc.length===1&&exc[0].count===1&&exc[0].special.length===4,"exceptional repair");
console.log({E1,E2,exc});

const marks=[exhaustive(pet),exhaustive(hs),sampled(hs,7,2000),sampled(hs,11,2000)];
assert(JSON.stringify(marks.map(x=>x.orientations??x.hist))==='[{"1":300},{"1":56700},{"1":2000},{"1":2000}]',"control census");
console.log(marks);
