"use strict";
const ck=(x,m)=>{if(!x)throw Error(m)},R=n=>Array.from({length:n},(_,i)=>i);
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a*b/gcd(a,b);
const T=n=>n*(n+1)/2;
for(let a=1;a<=50;a++)for(let b=1;b<=50;b++){
 for(const [F,name] of [[Math.max,"max"],[lcm,"lcm"]]){
  const lhs=F(a,1)+F(b,1),rhs=F(F(F(a+b,1),a),b);
  ck(lhs===a+b&&rhs===(name==="max"?a+b:(a+b)*a*b/gcd(a,b)**2),"absorption index");
 }
 ck(T(a+b+1)===T(a)+T(b)+(a+1)*(b+1),"triangle");
}
function wordCount(u,v){
 const fold=(i,j)=>u&&i===0&&j===2||v&&i===1&&j===3;
 const arc=(i,j)=>i<j?!fold(i,j):fold(j,i);
 let n=0;function go(w,L){if(!L.length)n++;else for(const j of L)if(!w.length||arc(w.at(-1),j))go([...w,j],L.filter(i=>i!==j));}
 go([],R(4));const rev=i=>3-i,other=(i,j)=>i<j?!(v&&i===0&&j===2||u&&i===1&&j===3):(v&&j===0&&i===2||u&&j===1&&i===3);
 ck(R(4).every(i=>R(4).every(j=>i===j||Boolean(arc(i,j))===Boolean(other(rev(j),rev(i))))),"converse");
 return [n,R(4).map(i=>R(4).filter(j=>i!==j&&arc(i,j)).length).sort().join("")];
}
const S=[wordCount(0,0),wordCount(0,1),wordCount(1,0),wordCount(1,1)];
ck(S.map(x=>x[0]).join()==="1,3,3,5"&&new Set(S.map(x=>x[1])).size===4,"four classes");
for(let m=2;m<17;m++)for(let x=0;x<70;x++)for(let y=0;y<70;y++){
 const r=x%m,s=y%m,k=(x-r)/m,l=(y-s)/m,z=r*s%m;
 ck(z+m*((r*s-z)/m+r*l+s*k+m*k*l)===x*y,"multiplication carry");
}
for(let m=1;m<40;m++)for(let L=1;L<40;L++)ck(R(L).filter(x=>(m-1)*x%L===0).length===gcd(m-1,L),"fixed points");
console.log({S,lcmRatios:[[49,50],[1,98],[49,49]].map(([a,b])=>[a,b,a*b/gcd(a,b)**2])});
