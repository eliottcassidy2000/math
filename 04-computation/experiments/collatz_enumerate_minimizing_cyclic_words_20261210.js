"use strict";
const assert=(ok,msg)=>{if(!ok)throw Error(msg);};
function minrot(s){
 const t=s+s,L=s.length;let i=0,j=1,k=0;
 while(i<L&&j<L&&k<L){
  if(t[i+k]===t[j+k]){k++;continue;}
  if(t[i+k]>t[j+k]){i+=k+1;if(i===j)i++;}else{j+=k+1;if(i===j)j++;}
  k=0;
 }
 return t.slice(Math.min(i,j),Math.min(i,j)+L);
}
function period(s){
 const p=new Int32Array(s.length);for(let i=1;i<s.length;i++){
  let j=p[i-1];while(j&&s[i]!==s[j])j=p[j-1];if(s[i]===s[j])j++;
  p[i]=j;
 }
 const u=s.length-p.at(-1);return s.length%u===0?u:s.length;
}
function compositions(B,n){if(n===1)return [[B]];let a=[];for(let j=1;j<=B-n+1;j++)a.push(...compositions(B-j,n-1).map(v=>[j,...v]));return a;}
function pend(c){const X=Array.from({length:c},(_,i)=>i);return [...X.filter(i=>i%2===0),...X.filter(i=>i%2).reverse()];}
function verify(p,T,orders,B,expected){
 const c=p.length,m=p.reduce((a,b)=>a*b,T.some(Boolean)?2:1), keys=new Set();
 function score(o,ph){
  let s=0;const Q=4*p.reduce((a,b)=>a*b,1);
  for(let i=0;i<c;i++){
   const j=(i+1)%c, a=o[i],b=o[j],t=p[a],u=p[b];
   const av=e=>(ph[a]^(T[a]&&e)?t-1:1);
   const bv=e=>(ph[b]^(T[b]&&e)?1:u-1);
   s+=(av(0)*bv(Number(j===0))+av(1)*bv(Number(j!==0)))*Q/(2*t*u);
  }
  return s;
 }
 function word(o,ph,width,shift){
  const base=[0];for(let i=1;i<c;i++)base.push(base[i-1]+width[i-1]);
  function H(i,k){const a=o[i],t=k+shift;
   return B*k+base[i]+width[i]*(Number(t%p[a]===0)^ph[a]^(T[a]&&(t%2)));
  }
  let s="";
  for(let k=0;k<m;k++)for(let i=0;i<c;i++){
   const j=(i+1)%c,d=H(j,k+Number(j===0))-H(i,k);
   assert(d>=0,"monotone");s+="U"+"V".repeat(d);
  }
  return s;
 }
 for(const o of orders){
  let best=-1,vec=[];
  for(let mask=0;mask<2**c;mask++){
   const ph=p.map((_,i)=>(mask>>i)&1),v=score(o,ph);
   if(v>best){best=v;vec=[];}if(v===best)vec.push(ph);
  }
  const anchor=T.indexOf(true);
  for(const ph of vec)if(anchor<0||ph[anchor]===0)for(const width of compositions(B,c)){
   const s=word(o,ph,width,0), key=minrot(s);
   assert(period(s)===s.length,"primitive");
   assert(!keys.has(key),"distinct cyclic gauge representatives");keys.add(key);
   for(const t of [1,2,43,m-1])assert(minrot(word(o,ph,width,t))===key,"clock rephasing");
  }
 }
 assert(keys.size===expected,"cyclic count");
 return keys.size;
}
const a=pend(4), b=[0,...a.slice(1).reverse()];
console.log(JSON.stringify({
 pure:verify([3,5,7,11],[false,false,false,false],[a,b],5,16),
 twisted:verify([3,5,7,11],[true,true,true,true],[a,b],5,8),
 mixed:verify([3,5,7],[false,true,true],[[0,1,2],[0,2,1]],4,12)
}));
