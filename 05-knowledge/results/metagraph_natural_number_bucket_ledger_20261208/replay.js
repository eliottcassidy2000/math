"use strict";
const R=n=>Array.from({length:n},(_,i)=>i),ck=(x,m)=>{if(!x)throw Error(m)};
for(let n=3;n<=6;n++){
 const V=R(n),P=V.flatMap(i=>V.filter(j=>j>i).map(j=>[i,j])),E=P.filter(([i,j])=>j-i>1),m=E.length,N=1<<m;
 const Q=[];function perm(w,s){if(!s.length)Q.push(w);else for(const j of s)perm([...w,j],s.filter(i=>i!==j));}perm([],V);
 const S=E.map(([i,j])=>E.findIndex(([a,b])=>a===n-1-j&&b===n-1-i));
 const sigma=R(N).map(x=>R(m).reduce((a,i)=>a|((x>>i&1)<<S[i]),0));
 const C=R(N).map(t=>{
  const A=V.map(()=>Array(n).fill(false));
  for(const [i,j] of P){const b=E.findIndex(([a,b])=>a===i&&b===j),e=b<0||Boolean(t>>b&1);A[i][j]=e;A[j][i]=!e;}
  let lo=1<<P.length, aut=0;
  for(const w of Q){let j=0,k=0;for(const [a,b] of P)k|=Number(A[w[a]][w[b]])<<j++;if(k<lo){lo=k;aut=1;}else if(k===lo)aut++;}
  return {lo,aut,score:V.map(i=>A[i].filter(Boolean).length).sort().join("")};
 });
 const U=C.map((z,i)=>Math.min(z.lo,C[sigma[i]].lo)), ids=[...new Set(U)].sort((a,b)=>a-b), ix=new Map(ids.map((u,i)=>[u,i+1]));
 const fibre=U.map(u=>ix.get(u)), rows=ids.map(u=>{const i=U.indexOf(u),z=C[i];return {s:z.lo===C[sigma[i]].lo?1:2,aut:z.aut,score:z.score,mass:0};});
 const f=R(m).filter(i=>S[i]===i),r=R(m).filter(i=>S[i]>i);
 const L=R(N).map(t=>[f.filter(i=>t>>i&1).length,r.filter(i=>(t>>i&1)&&(t>>S[i]&1)).length,r.filter(i=>((t>>i)^(t>>S[i]))&1).length].join(","));
 const sheets=C.map((z,i)=>Number(z.lo!==U[i]));
 const raw=new Map(), lifted=new Map(),back=new Map(),nodeWord=(i,s)=>2*(i-1)+s;
 const add=(M,k,b=1)=>M.set(k,(M.get(k)||0)+b),key=(l,i,j)=>l+"/"+[Math.min(i,j),Math.max(i,j)].join(",");
 for(const i of fibre)rows[i-1].mass++;
 for(let t=0;t<N;t++)for(let u=t+1;u<N;u++){
  const i=fibre[t],j=fibre[u],s=sheets[t],d=sheets[u],l=L[t^u],a=rows[i-1].s,b=rows[j-1].s;
  const k=key(l,i,j);if(!raw.has(k))raw.set(k,{blue:0,mirror:0,black:0,cross:0});
  const q=raw.get(k);
  const color=sigma[t]===t&&sigma[u]===u?"blue":sigma[t]===u?"mirror":"black";
  q[color]++;if(color==="black"&&a===2&&b===2&&s!==d)q.cross++;
  add(lifted,key(l,nodeWord(i,s),nodeWord(j,d))+"/"+color);
 }
 const full=L[N-1],antipodal=[];
 for(const [k,q] of raw){
  const [l,ij]=k.split("/"),[i,j]=ij.split(",").map(Number),a=rows[i-1].s,b=rows[j-1].s;
  ck(q.black%2===0&&q.cross%2===0,"natural buckets");
  const A=(s,d,w,col)=>{if(w)add(back,key(l,nodeWord(i,s),nodeWord(j,d))+"/"+col,w);};
  ck(!q.blue||a===1&&b===1,"blue");
  A(0,0,q.blue,"blue");
  ck(!q.mirror||i===j,"mirror");
  A(0,a===2?1:0,q.mirror,"mirror");
  const u=q.black/2,v=q.cross/2;
  if(a===1&&b===1)A(0,0,2*u,"black");
  else if(a===2&&b===1){A(0,0,u,"black");A(1,0,u,"black");}
  else if(a===1&&b===2){A(0,0,u,"black");A(0,1,u,"black");}
  else {A(0,0,u-v,"black");A(1,1,u-v,"black");A(0,1,v,"black");A(1,0,v,"black");}
  if(l===full)antipodal.push([i,j,q.blue,u,v]);
 }
 ck(lifted.size===back.size&&[...lifted].every(([k,w])=>back.get(k)===w),"decoded every unmerged colored edge");
 const deg=rows.map(()=>0);for(const [i,j,b,h] of antipodal){deg[i-1]+=b+2*h;deg[j-1]+=b+2*h;}
 ck(rows.every((q,i)=>deg[i]===q.mass&&q.mass%q.s===0),"degree and mass");
 const tournamentCount=rows.reduce((a,q)=>a+q.s,0);
 console.log({n,tournamentCount,nodes:rows.length,nonzeroRows:raw.size,antipodalRows:antipodal.length,example:n===4?{rows,antipodal}:undefined});
}
