"use strict";
const ck=(x,m)=>{if(!x)throw Error(m)},R=n=>Array.from({length:n},(_,i)=>i);
for(let r=0;r<=7;r++){
 const orbits=new Map(),first=R(r+1).map(()=>0);
 for(let w=0;w<4**r;w++){
  const D=R(r).map(i=>(w>>(2*i))&3),S=D.map(x=>x===1?2:x===2?1:x);
  const key=D.join("")<S.join("")?D.join(""):S.join("");
  const A=D.map(x=>x===0?"0":x===3?"2":"u").join("");
  if(!orbits.has(A))orbits.set(A,new Set());orbits.get(A).add(key);
 }
 let total=0;
 for(const [A,S] of orbits){
  const d=A.split("u").length-1,j=A.indexOf("u");
  ck(S.size===(d?2**(d-1):1),"ternary word fibre");
  first[j<0?0:j+1]+=S.size;total+=S.size;
 }
 ck(orbits.size===3**r&&total===(4**r+2**r)/2,"orbital counts");
 ck(first[0]===2**r&&R(r).every(j=>first[j+1]===2**j*4**(r-j-1)),"first-anchor depth");
 console.log({r,unmarked:orbits.size,globalMirrorOrbits:total,first});
}
for(const f of [x=>x,x=>-x-1]){
 const e=([a,b])=>[b,a],s=([a,b])=>[f(a),f(b)],key=a=>a.join();
 for(let a=-2;a<=1;a++)for(let b=-2;b<=1;b++)if(a!==b){
  const w=[a,b],C=[w,e(w),s(w),e(s(w))],d=new Set(C.map(key)).size,blue=f(a)===a&&f(b)===b,mirror=f(a)===b;
  ck(d===(blue||mirror?2:4),"edge orbit");
 }
}
for(let k=0;k<50;k++){
 const seq=R(4).map(i=>[(k+i)%7,(2*k+i)%5]);
 let a=1,b=0;
 for(const [p,x] of seq)[a,b]=[a*p+b*x,a*x+b*p];
 ck(a+b===seq.reduce((s,[p,x])=>s*(p+x),1)&&a-b===seq.reduce((s,[p,x])=>s*(p-x),1),"nested twin recurrence");
}
