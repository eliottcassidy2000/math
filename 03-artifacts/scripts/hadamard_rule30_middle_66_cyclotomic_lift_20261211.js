'use strict';
const d=51, K=[0,31,62,137], Q=[307,647,919], q=257;
function pow(a,n,p){let y=1;for(;n;n>>=1,a=a*a%p)if(n&1)y=y*a%p;return y;}
const R=Q.map(p=>Array.from({length:p-2},(_,i)=>i+2).find(x=>pow(x,51,p)===1&&K.reduce((a,k)=>a+pow(x,k,p),0)%p===0));
if(!R.every(Boolean))throw Error("roots");
const W=Q.map((p,i)=>Array.from({length:d},(_,j)=>pow(R[i],j,p)));
const A=Array.from({length:d},(_,i)=>Array.from({length:2*d},(_,j)=>j<d?K.filter(k=>(j+k)%d===i).length:+(j===i+d)));
for(let i=0;i<d;i++){
 let j=A.findIndex((r,k)=>k>=i&&r[i]);if(j<0)throw Error("singular");
 [A[i],A[j]]=[A[j],A[i]];let v=1;while(A[i][i]*v%q!==1)v++;
 A[i]=A[i].map(x=>x*v%q);
 for(let j=0;j<d;j++)if(j!==i){let b=A[j][i];A[j]=A[j].map((x,k)=>(x-b*A[i][k]+q*q)%q);}
}
const M=A.map(r=>r.slice(d)),base=M.map(r=>r.reduce((s,c)=>s+5*c,0));
const key=(a,b,c)=>(a*Q[1]+b)*Q[2]+c;
function test(n){
 const e=4*n-255,split=e>>1;const L=new Map(),v=[];
 function collect(count,j,a,b,c){
  if(!count){
   const z=key(a,b,c),h=L.get(z)||[];
   h.push(v.slice());L.set(z,h);return;
  }
  for(let i=j;i<d;i++){v.push(i);collect(count-1,i,(a+W[0][i])%Q[0],(b+W[1][i])%Q[1],(c+W[2][i])%Q[2]);v.pop();}
 }
 collect(split,0,0,0,0);
 let matches=0,possible=0;const list=[];
 function scan(count,j,a,b,c){
  if(!count){
   for(const u of L.get(key((Q[0]-a)%Q[0],(Q[1]-b)%Q[1],(Q[2]-c)%Q[2]))||[]){
    if(u[u.length-1]>v[0])continue;matches++;let sum=0;
    for(let r=0;r<d;r++){
     let t=base[r];for(const j of u)t+=M[r][j];for(const j of v)t+=M[r][j];sum+=t%q;
     if(sum>n)break;
    }
    if(sum===n){possible++;list.push(u.concat(v));}
   }
   return;
  }
  for(let i=j;i<d;i++){v.push(i);scan(count-1,i,(a+W[0][i])%Q[0],(b+W[1][i])%Q[1],(c+W[2][i])%Q[2]);v.pop();}
 }
 scan(e-split,0,0,0,0);return {n,R,matches,possible,list};
}

function lift(n){
 const C=test(n).list,F=[11,751,4591],U=[3,414,1831],d=255,p=257;
 const W=F.map((f,j)=>{
  if(U[j]===1||pow(U[j],d,f)!==1||K.reduce((s,k)=>s+pow(U[j],k,f),0)%f!==0)throw Error("invalid root");
  return Array.from({length:d},(_,i)=>pow(U[j],i,f));
 });
 const A=Array.from({length:d},(_,i)=>Array.from({length:2*d},(_,j)=>j<d?K.filter(k=>(j+k)%d===i).length:+(j===i+d)));
 for(let i=0;i<d;i++){
  let j=A.findIndex((r,k)=>k>=i&&r[i]);if(j<0)throw Error("full singular");
  [A[i],A[j]]=[A[j],A[i]];let v=1;while(A[i][i]*v%p!==1)v++;
  A[i]=A[i].map(x=>x*v%p);
  for(let j=0;j<d;j++)if(j!==i&&A[j][i]){let b=A[j][i];A[j]=A[j].map((x,k)=>(x-b*A[i][k]+p*p)%p);}
 }
 const M=A.map(r=>r.slice(d)),base=M.map(r=>r.reduce((s,c)=>s+c,0)),key=(a,b,c)=>(a*751+b)*4591+c;
 let rootMatches=0,positive=0, witness=null;
 for(const z of C){
  const cut=z.length>>1,L=new Map(),u=[],v=[];
  function half(i,a,b,c){
   if(i===cut){let k=key(a,b,c),bkt=L.get(k)||[];bkt.push(u.slice());L.set(k,bkt);return;}
   for(let j=z[i];j<d;j+=51){u.push(j);half(i+1,(a+W[0][j])%11,(b+W[1][j])%751,(c+W[2][j])%4591);u.pop();}
  }
  half(0,0,0,0);
  function rest(i,a,b,c){
   if(i===z.length){
    for(const u of L.get(key((11-a)%11,(751-b)%751,(4591-c)%4591))||[]){
     rootMatches++;let sum=0;const x=[];
     for(let r=0;r<d;r++){
      let t=base[r];for(const j of u)t+=M[r][j];for(const j of v)t+=M[r][j];t%=p;
      if(t>1)break;sum+=t;if(t)x.push(r);
      if(r===d-1&&sum===n){positive++;if(!witness)witness=x;}
     }
    }return;
   }
   for(let j=z[i];j<d;j+=51){v.push(j);rest(i+1,(a+W[0][j])%11,(b+W[1][j])%751,(c+W[2][j])%4591);v.pop();}
  }
  rest(cut,0,0,0);
 }
 return {n,projected:C.length,rootMatches,positive,witness};
}
const r=lift(66);
if(r.projected!==1734||r.rootMatches!==0)throw Error("66-cover certificate");
console.log(r);