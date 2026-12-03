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

 const example=choices.flatMap(c=>c[0][1]), count=choices.reduce((z,c)=>z*c.length,1);
 assert(example.filter(([,side])=>side===0).length===a,"capacity follows from saturation");
 return {count,example,free:choices.filter(c=>c.length===2).map(c=>c[0][1].length)};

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

function exactFree(A){
 const n=A.length, d=A[0].filter(Boolean).length;
 let tests=0;
 for(let u=0;u<n;u++)for(let v=u+1;v<n;v++){
  const left=[],right=[];
  for(let x=0;x<n;x++)if(x!==u&&x!==v){
   if(A[u][x]&&!A[v][x])left.push(x);
   if(A[v][x]&&!A[u][x])right.push(x);
  }
  assert(left.length===d-1&&right.length===d-1,"discriminating neighbors");
  const B=A.map(row=>row.slice());for(const x of left)B[u][x]=B[x][u]=false;for(const x of right)B[v][x]=B[x][v]=false;
  const D=solve(B,u,v,[...left,...right],d-1);
  assert(D.count===2&&String(D.free)===String([2*(d-1)]),"free component size");
  const reach=(x,y)=>B[x][y]||B[x].some((b,z)=>b&&B[z][y]);
  const check=[...left,...right];
  for(let i=0;i<check.length;i++)for(let j=i+1;j<check.length;j++)assert(reach(check[i],check[j])===(i<d-1&&j>=d-1),"conflict graph complete bipartite");
  tests++;
 }
 return {d,tests};
}
console.log(exactFree(pet));console.log(exactFree(hs));
console.log(exhaustive(pet));
console.log(sampled(hs,7,500));console.log(sampled(hs,11,500));
