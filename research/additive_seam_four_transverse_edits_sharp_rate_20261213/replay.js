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
function lift(n,m,T){
 const E=[],colors=[];
 const id=(a,x,w)=>(a*8+x)*m+w;
 for(let a=0;a<n;a++)for(let x=0;x<8;x++)for(let w=0;w<m;w++)colors.push(x);
 for(const [a,b,c,v] of T)for(let x=0;x<8;x++)for(let w=0;w<m;w++)E.push([id(a,x,w),id(b,x^D[c],(w+v)%m)]);
 return [n*8*m,E,colors];
}
function four(m){
 const T=[];
 for(let u=0;u<4;u++)for(let j=0;j<3;j++){
  const a=4+3*u+j;
  T.push([a,(u+j+1)%4,u,0]);
  for(let s=0;s<3;s++)T.push([a,16+3*s+j,(u+3-s)%4,u*s]);
 }
 return lift(25,m,T);
}
function five(m){
 const E=[],colors=[];
 const id=(a,x,w)=>(a*8+x)*m+w;
 for(let a=0;a<13;a++)for(let x=0;x<8;x++)for(let w=0;w<m;w++)colors.push(x);
 let n=4;
 for(let i=0;i<3;i++){
  for(let x=0;x<8;x++)for(let w=0;w<m;w++)E.push([id(0,x,w),id(i+1,x^D[i],w)]);
  for(let j=0;j<4;j++)if(i!==j){
   const b=n++;
   for(let x=0;x<8;x++)for(let w=0;w<m;w++)E.push([id(i+1,x,w),id(b,x^D[j],w)]);
   let v=0;
   for(let c=0;c<4;c++)if(c!==j){
    for(let x=0;x<8;x++)if(!(wt(x)&1))for(let w=0;w<m;w++)
       E.push([id(b,x,w),id(b,x^D[c],(w+v)%m)]);
    v++;
   }
  }
 }
 return [13*8*m,E,colors];
}
// A fallback is K4,4 on phases, not on row types. Build directly.
function filler(m){
 const L=[0,3,5,6],R=[1,2,4,7],E=[],labels=[];
 for(let x=0;x<8;x++)for(let w=0;w<m;w++)labels.push(x);
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)for(let w=0;w<m;w++)E.push([L[i]*m+w,R[j]*m+(w+i*j)%m]);
 return [8*m,E,labels];
}
function sixTypes(){
 const T=[], Cs=[];
 for(let v=0;v<4;v++)for(let u=0;u<4;u++)if(v!==u){
   const a=4+Cs.length/3;T.push([v,a,u,0]);
   for(let c=0;c<4;c++)if(c!==u){T.push([a,16+Cs.length,c,0]);Cs.push(c);}
 }
 const used=Cs.map(()=>new Set());
 for(let c=0;c<4;c++){
  const candidates=Cs.map((v,i)=>v!==c?i:-1).filter(i=>i>=0),M=Array(27).fill(-1);
  function aug(i,S){for(let j=0;j<27;j++)if(!used[i].has(j)&&!S.has(j)){S.add(j);if(M[j]<0||aug(M[j],S)){M[j]=i;return true;}}return false;}
  for(const i of candidates)assert(aug(i,new Set()),'Hall matching');
  for(let j=0;j<27;j++){const i=M[j];used[i].add(j);T.push([16+i,52+j,c,0]);}
 }
 assert(T.length===156&&Cs.length===36,'type budget');
 return T;
}
function tuneSix(T){
 const adj=Array.from({length:79},()=>[]);
 T.forEach(([a,b,c],i)=>{adj[a].push([b,c,i,1]);adj[b].push([a,c,i,-1]);});
 const cycles=[];
 for(let s=0;s<79;s++){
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
for(const m of [7,8,13])check(...four(m),4,[48,25]);
for(const m of [5,7,13])check(...five(m),5,[51,26]);
const [q,E,L]=four(8),[b,F,M]=filler(56);
check(q+b,E.concat(F.map(([x,y])=>[x+q,y+q])),L.concat(M),4);
const tuned=tuneSix(sixTypes());
console.log({sixCyclicSheets:tuned.m,shortColorClosedTypeCycles:tuned.cycles});
check(...lift(79,tuned.m,tuned.T),6,[156,79]);
