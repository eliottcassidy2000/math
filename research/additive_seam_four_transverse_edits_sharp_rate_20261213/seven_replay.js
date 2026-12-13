'use strict';
const assert=(x,m)=>{if(!x)throw Error(m)};
const D=[1,2,4,7],wt=x=>x.toString(2).replaceAll('0','').length;
function check(q,E,labels,t,eq){
 const A=Array.from({length:q},()=>[]),seen=new Set();
 for(const [x,y] of E){
  assert(x!==y&&!seen.has(Math.min(x,y)+','+Math.max(x,y)),'simple probe');
  seen.add(Math.min(x,y)+','+Math.max(x,y));A[x].push(y);A[y].push(x);
  assert((wt(labels[x])^wt(labels[y]))&1,'phase bipartition');
 }
 for(let x=0;x<q;x++){
  const c=A[x].map(y=>labels[x]^labels[y]);assert(c.every(d=>D.includes(d))&&new Set(c).size===c.length,'circuit or basis');
  assert(A[x].length===3||A[x].length===4,'degree');
 }
 const L=A.map((a,i)=>a.length===3?i:-1).filter(i=>i>=0);
 for(const x of L){
  let frontier=[x],P=new Set([x]);
  for(let step=1;step<t;step++){
   let R=[];for(const v of frontier)for(const w of A[v])if(!P.has(w)){P.add(w);assert(A[w].length!==3,'two low leaves too close');R.push(w)}
   frontier=R;
  }
 }
 // In a bipartite graph, a second simple path of the same length <= t/2
 // to the same endpoint detects a short cycle (starting on that cycle).
 for(let x=0;x<q;x++){
  let queue=[[x,-1]],vis=new Set([x]);
  for(let step=1;step<=t/2;step++){
   let R=[];for(const [v,p] of queue)for(const w of A[v])if(w!==p){
     assert(!vis.has(w),'short cycle');vis.add(w);R.push([w,v]);
   }queue=R;
  }
 }
 if(eq)assert(E.length*eq[1]===q*eq[0],'rate equality');
 console.log({t,rows:q,probes:E.length,low:L.length});
}
function tune(T,N){
 const adj=Array.from({length:N},()=>[]);
 T.forEach(([a,b,c],i)=>{adj[a].push([b,c,i,1]);adj[b].push([a,c,i,-1]);});
 const cycles=[];
 for(let s=0;s<N;s++){
  function go(x,X,path,xor){
   for(const [u,c,i,k] of adj[x]){
    if(u===s){
      if((path.length===3||path.length===5)&&xor===c&&path[0][0]<i)cycles.push([...path,[i,k]]);
    }else if(u>s&&!X.has(u)&&path.length<5){X.add(u);go(u,X,[...path,[i,k]],xor^c);X.delete(u);}
   }
  }
  go(s,new Set([s]),[],0);
 }
 const maxs=Array.from({length:T.length},()=>[]);
 for(const cycle of cycles){const j=Math.max(...cycle.map(x=>x[0]));maxs[j].push(cycle);}
 for(let j=0;j<T.length;j++){
  const banned=new Set();
  for(const cycle of maxs[j]){
   let s=0,k=0;for(const [i,sgn] of cycle)if(i===j)k=sgn;else s+=sgn*T[i][3];
   banned.add(-k*s);
  }
  let v=0;while(banned.has(v))v++;T[j][3]=v;
 }
 let top=0;for(const cycle of cycles){const v=cycle.reduce((s,[i,k])=>s+k*T[i][3],0);assert(v!==0,'zero voltage');top=Math.max(top,Math.abs(v));}
 return {T,m:top+1,cycles:cycles.length};
}

function baseSeven(){
 const labels=[],T=[];
 function addType(){
  const z=labels.length;
  for(let x=0;x<8;x++)labels.push(x);
  return z;
 }
 function edge(a,b,k){for(let x=0;x<8;x++)T.push([a+x,b+(x^D[k]),k,0]);}
 function children(a,forbid,depth){
  if(depth===0){
   for(let k=0;k<4;k++)if(k!==forbid)for(let x=0;x<8;x++)if(!(wt(x)&1))T.push([a+x,a+(x^D[k]),k,0]);
   return;
  }
  for(let k=0;k<4;k++)if(k!==forbid){const b=addType();edge(a,b,k);children(b,k,depth-1);}
 }
 children(addType(),3,3);
 assert(labels.length===320&&T.length===636,'base packet');
 return {labels,T};
}
const {labels,T}=baseSeven(), v=tune(T,labels.length), m=v.m, E=[];
for(const [a,b,c,d] of T)for(let w=0;w<m;w++)E.push([a*m+w,b*m+(w+d)%m]);
const L=labels.flatMap(x=>Array(m).fill(x));
console.log({detection:7,sheets:m,typeCycleCount:v.cycles});
check(L.length,E,L,7,[159,80]);
