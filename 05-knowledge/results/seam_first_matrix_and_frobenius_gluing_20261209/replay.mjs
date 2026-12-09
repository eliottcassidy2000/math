// node replay.mjs
const ck=(x,s)=>{if(!x)throw Error(s);},eq=(a,b)=>JSON.stringify(a)===JSON.stringify(b);
const mod=x=>(x%5+5)%5;
const mm=(A,B,boolean=false)=>A.map(row=>B[0].map((_,j)=>{
 const z=row.reduce((s,a,k)=>s+a*B[k][j],0);
 return boolean?+!!z:z;
}));
const lift=(n,m,v)=>Array.from({length:n},(_,i)=>Array.from({length:m},(_,j)=>(v>>(i*m+j))&1));
const I=[[1,0],[0,1]];
for(const bool of [false,true]){
 let ct=0;
 for(let a=0;a<64;a++)for(let b=0;b<64;b++){
  const A=lift(3,2,a),B=lift(2,3,b),C=mm(A,B,bool);
  if(!eq(C.slice(0,2).map(r=>r.slice(0,2)),I))continue;
  ct++;ck(eq(mm(C.map(r=>r.slice(0,2)),C.slice(0,2),bool),C),"identity anchors");
 }
 ck(ct>0,"nonempty anchor cases");
}
const A1=[[1],[1]],A2=[[2],[7]],B1=[[1,1]],B2=[[3,8]];
const C1=mm(A1,B1),C2=mm(A2,B2),red=A=>A.map(a=>a.map(mod));
ck(eq(red(C1),red(C2)),"glued output");
for(const s of [-1,1])for(const t of [-1,1])ck(mod(s-2*t)!==0,"primitive factors cannot be glued freely");
const G=[[2,5],[5,13]],Gi=[[13,-5],[-5,2]],E0=[[1,0],[0,0]],E1=mm(mm(Gi,E0),G);
ck(eq(mm(G,Gi),I)&&eq(mm(E1,E1),E1)&&eq(red(E1),E0),"explicit idempotent");
const Aa1=mm([[1,0],[1,0]],G),Aa2=[[2,0],[7,0]],Bb1=mm(Gi,[[1,1],[0,0]]),Bb2=[[3,8],[0,0]];
ck(eq(red(Aa1),red(Aa2))&&eq(red(Bb1),red(Bb2)),"glued width-two frame");
ck(eq(mm(mm(Aa1,E1),Bb1),C1)&&eq(mm(mm(Aa2,E0),Bb2),C2),"projective factor");
let d=Infinity;
for(const s of [-1,1])for(const t of [-1,1])for(let i=0;i<9;i++)for(let j=0;j<9;j++){
 const a=s*5**i,b=t*5**j;
 if(mod(a-2*b)===0)d=Math.min(Math.abs(a*b),d);
}
ck(d===25,"effective conductor-supported defect");
const basis=[[2,5],[1,0]],w=[[5,0],[-1,5]];
ck(eq(mm(basis,w),[[5,25],[5,0]])&&w[0][0]*w[1][1]-w[0][1]*w[1][0]===25,"cokernel presentation");
console.log("anchored factors, forced seam, explicit complement and length-two defect passed");
