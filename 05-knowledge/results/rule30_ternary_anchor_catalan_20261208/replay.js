"use strict";
const R=n=>Array.from({length:n},(_,i)=>i),ck=(x,m)=>{if(!x)throw Error(m)},pc=x=>{let n=0;while(x){x&=x-1;n++;}return n};
function rule(w,r){
 const b=i=>w>>((i+r)%r)&1;
 return R(r).reduce((a,i)=>a|((b(i-1)^(b(i)|b(i+1)))<<i),0);
}
for(let r=1;r<=7;r++){
 const N=1<<r,groups=new Map();
 for(let x=0;x<N;x++)for(let y=x;y<N;y++){
  const d=x^y,t=R(r).map(i=>d>>i&1?"u":x>>i&1?"2":"0").join(""),u=rule(x,r)^rule(y,r);
  if(!groups.has(t))groups.set(t,new Map());const g=groups.get(t);g.set(u,(g.get(u)||0)+1);
  for(let i=0;i<r;i++){
   const j=(i+1)%r,l=(i+r-1)%r;
   if((d>>i&1)&&(d>>j&1))ck(((u>>i)^(d>>l))%2===1-(((x>>i)^(x>>j))&1),"adjacent derivative");
  }
 }
 let full=0,one=0;
 for(const [t,g] of groups){
  const c=[...t].filter(x=>x==="u").length;
  const blocks=c===r?1:[...t].filter((x,i)=>x==="u"&&t[(i+r-1)%r]!=="u").length;
  ck(g.size===(c?2**(c-blocks):1)&&[...g.values()].every(x=>x===(c?2**(blocks-1):1)),"periodic ambiguity");
  if(c===r)ck([...g.keys()].every(w=>pc(w)%2===0),"even derivative");
  const count=[...g.values()].reduce((a,b)=>a+b,0);full+=count;if(c===1)one+=2*count;
 }
 ck(groups.size===3**r&&full===N*(N+1)/2&&one===r*N,"coarse, marked, Cullen center");
 ck((full===3**r+1)===(r===2)&&((one+1===3**r)===(r<3)),"unique coincidence");
 console.log({r,coarse:groups.size,marked:full,cullen:one+1,woodall:one-1});
}
