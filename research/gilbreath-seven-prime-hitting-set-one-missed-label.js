'use strict';

function check(ps,N){
 const P=ps.reduce((a,b)=>a*b,1),one=1n,full=(one<<BigInt(P))-one;
 let U=0n;for(let x=P-1;x>=0;x--)U=(U<<one)|BigInt(+ps.every(p=>x%p));
 const D=full^U,vv=Array.from({length:P},(_,v)=>BigInt(2*v%P)),rr=vv.map(x=>BigInt(P)-x),neg=vv.map((_,i)=>(P-i)%P);
 const rot=(x,i)=>x===0n?0n:((x<<vv[i])|(x>>rr[i]))&full;
 const cm=vv.map((_,i)=>D|rot(D,i));
 let F=[],G=[];
 for(let i=0;i<P;i++){const V=rot(U,i),W=rot(V,i);F.push(U&V&W);G.push((D&V&W)|(U&(full^V)&W)|(U&V&(full^W)));}
 let A=new Array(P),B=new Array(P),last=-1,firstAfter=-1,literal=[],prefix=-1,at252=null;
 for(let q=0;q<=N;q++){
   let hit=false,any=false;
   for(let i=0;i<P;i++){
     if(F[i]||G[i])any=true;else continue;
     const x=rot(F[neg[i]],i),y=rot(G[neg[i]],i);
     const z=(F[i]&(x|y))|(G[i]&x)|(G[i]&y&cm[i]);
     if(z){hit=true;break}
   }
   if(hit){last=q;literal.push(q);if(q>=252&&firstAfter<0)firstAfter=q}
   if(q===252)at252=hit;
   if(!any){prefix=q;break}
   const h=(q+1)%P;
   for(let i=0;i<P;i++){let a=i+h,b=i-h;if(a>=P)a-=P;if(b<0)b+=P;let f=rot(F[a]|F[b],i),g=rot(G[a]|G[b],i);A[i]=f&U;B[i]=(g&U)|(f&D)}
   [F,A]=[A,F];[G,B]=[B,G];
 }
 return {ps,P,last,prefix,at252,firstAfter,late:literal.filter(q=>q>=252)};
}
const a=check([3,5,19,29],450),b=check([3,5,23,29],450);if(a.last!==220||a.prefix!==417||b.prefix!==428||b.late.join()!=="265,285"||b.at252)throw Error("one-fault wheel certificate");console.log({a,b});
