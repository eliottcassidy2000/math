"use strict";
const assert=(b,m)=>{if(!b)throw Error(m);};
const c=i=>i===0?1:-1;
function sign(d,i,j){
  if(!d)return 1;
  const h=1<<(d-1),a=i%h,b=j%h;
  if(i<h&&j<h)return sign(d-1,a,b);
  if(i<h)return c(a)*sign(d-1,a,b);
  if(j<h)return sign(d-1,b,a);
  return -c(a)*sign(d-1,b,a);
}
function assoc(a,b,c){
 return +(sign(3,a,b)*sign(3,a^b,c)!==sign(3,b,c)*sign(3,a,b^c));
}
const tetra=[1,2,4,3], ts=[];
for(let i=0;i<4;i++) ts.push(assoc(...tetra.filter((_,j)=>j!==i)));
assert(ts.join(",")==="1,1,0,1","octonion tetrahedron");
let ai=0;for(let a=0;a<8;a++)for(let b=0;b<8;b++)for(let c=0;c<8;c++)ai+=assoc(a,b,c);
assert(ai===168,"octonion associator census");
function realization(twist){
 const compat=(a,b)=>a!==b&&(a>>1)!==(b>>1)&&
    (((a^b)&1)===+(twist&&Math.min(a>>1,b>>1)===0&&Math.max(a>>1,b>>1)===2));
 const owners=Array.from({length:6},()=>[]),mate=[];
 function alloc(){const x=mate.length;mate.push(x+1,x);return x;}
 const done=new Set();
 for(let a=0;a<6;a++)for(let b=a+1;b<6;b++)if(!compat(a,b)&&!done.has(a*6+b)){
   const v=alloc(),aa=a^1,bb=b^1;
   owners[a].push(v);owners[b].push(v);
   owners[aa].push(v+1);owners[bb].push(v+1);
   done.add(a*6+b);done.add(Math.min(aa,bb)*6+Math.max(aa,bb));
 }
 const cycles=[];
 for(let a=0;a<6;a+=2){
  const q=[];for(const v of owners[a])q.push(v,alloc());q.push(alloc());
  cycles[a]=q;cycles[a+1]=q.slice().reverse().map(v=>mate[v]);
 }
 const A=Array.from({length:mate.length},()=>Array(mate.length));
 function arc(u,v){assert(u!==v&&A[u][v]!==false,"arc conflict");A[u][v]=true;A[v][u]=false;}
 for(const q of cycles)q.forEach((v,i)=>arc(v,q[(i+1)%q.length]));
 for(let a=0;a<mate.length;a++)for(let b=a+1;b<mate.length;b++)if(A[a][b]===undefined){arc(a,b);arc(mate[b],mate[a]);}
 for(let a=0;a<mate.length;a++)for(let b=0;b<mate.length;b++)if(a!==b)assert(A[a][b]===A[mate[b]][mate[a]],"reflection");
 let count=0;
 for(let x=0;x<64;x++){
   const ix=cycles.map((_,i)=>i).filter(i=>x>>i&1);
   const v=ix.flatMap(i=>cycles[i]);
   if(new Set(v).size===v.length)count+=2**ix.length;
 }
 return [mate.length,count];
}
const f=realization(false),g=realization(true);
assert(f[1]===53&&g[1]===37,"marked values");
function lower(k) {
 let best=Infinity,arg=-1;
 for(let m=0;m<1596;m++){
  const a=Math.floor(2*m/57),r=2*m%57,W=57*a*(a-1)/2+r*a,B=1596-m;
  if(2*W+2*m>m*(56+k))continue;
  const T=Math.max(0,W-m*(k-1));
  if(T>55*B)continue;
  const t=Math.floor(T/(k*B)),s=T%(k*B);
  const b=Math.max(B,k*B*t*(t-1)/2+s*t);
  if(b<best){best=b;arg=m;}
 }
 return [28*best,arg];
}
assert(lower(7)[0]===28196&&lower(8)[0]===27188,"integer minimum");
console.log({octonionAssociatorTriples:ai,tetrahedron:ts,marked:[f,g],squareBounds:[lower(7),lower(8)]});
