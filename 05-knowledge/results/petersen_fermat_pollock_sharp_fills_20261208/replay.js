'use strict';
const ck=(x,m)=>{if(!x)throw Error(m)};
const rng=n=>Array.from({length:n},(_,i)=>i);
const mod=(a,p)=>((a%p)+p)%p;
function modular(p,expected){
 const V=rng(p*p).slice(1).filter(n=>n<mod(-Math.floor(n/p),p)*p+mod(-n%p,p));
 const uv=n=>[Math.floor(n/p),n%p];
 const d=(u,v)=>{const [a,b]=uv(u),[c,d]=uv(v);return mod(a*d-b*c,p)};
 const adj=(x,y)=>[1,p-1].includes(d(x,y));
 const slope=x=>{const [a,b]=uv(x);return b?mod(a*rng(p).find(t=>t*b%p===1),p):p;};
 const base=V.filter(x=>slope(x)===p), links=new Set();
 for(const x of base){
  const A=V.filter(y=>adj(x,y));
  ck(A.length===p&&new Set(A.map(slope)).size===p,'unique neighbor per direction');
  ck(A.every(y=>A.filter(z=>adj(y,z)).length===2),'cyclic link');
  const E=A.flatMap(y=>A.filter(z=>slope(y)<slope(z)&&adj(y,z)).map(z=>slope(y)+','+slope(z))).sort().join(';');
  links.add(E);
 }
 ck(links.size===expected,'projected link counts');
}
const projective=(p)=>{
 const dirs=rng(p+1),v=i=>i===p?[1,0]:[i,1],d=(i,j)=>{const [a,b]=v(i),[c,e]=v(j);return mod(a*e-b*c,p)};
 const qr=new Set(rng(p).slice(1).map(x=>x*x%p));
 return dirs.flatMap(i=>dirs.flatMap(j=>j>i?dirs.filter(k=>k>j&&qr.has(mod(d(i,j)*d(j,k)*d(k,i),p))).map(k=>[i,j,k]):[]));
};
modular(3,1);modular(5,1);modular(7,3);modular(17,4);modular(31,15);
const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push((1<<i)|(1<<j));
const E=[];for(let i=0;i<10;i++)for(let j=i+1;j<10;j++)if(!(V[i]&V[j]))E.push([i,j]);
const F=rng(1024).filter(m=>rng(10).filter(i=>m>>i&1).length===5).map(m=>E.map((e,i)=>e.every(j=>m>>j&1)?i:-1).filter(x=>x>=0)).filter(L=>L.length===5);
ck(F.length===12,'pentagons');
const face5=projective(5);
ck(face5.length===10,'ten faces');
const D=face5.map(a=>face5.map(b=>+(a.filter(v=>b.includes(v)).length===2)));
ck(D.every(row=>row.reduce((a,b)=>a+b,0)===3),'dual cubic');
ck(D.every((row,i)=>row.every((c,j)=>i===j||row.reduce((s,x,k)=>s+x*D[j][k],0)===1-c)),'dual Moore');
console.log('prime-five quotient face list',face5);
const good=rng(4096).filter(m=>rng(15).every(i=>F.filter((L,j)=>(m>>j&1)&&L.includes(i)).length===2));
ck(good.join()==='1625,2470'&&(good[0]^good[1])===4095,'two complementary surfaces');
const A=F.filter((_,i)=>good[0]>>i&1),B=A.map(L=>F.find(K=>K.every(x=>!L.includes(x))));
for(let i=0;i<6;i++)for(let j=0;j<6;j++){
 const meet=(a,b)=>a.filter(v=>b.includes(v)).length;
 ck(meet(A[i],A[j])===(i===j?5:1)&&meet(B[i],B[j])===(i===j?5:1)&&meet(A[i],B[j])===(i===j?0:2),'block Gram');
}
const coins=[
 [17,5,n=>n*(n+1)*(n+2)/6],
 [17,7,n=>(2*n**3+n)/3],
 [23,9,n=>n**3],
 [95,15,n=>n*(5*n*n-5*n+2)/2],
 [79,22,n=>n*(3*n-1)*(3*n-2)/2]
];
for(const [N,k,f] of coins){
 const a=[0];for(let n=1;n<=N;n++)a[n]=Math.min(...rng(N).map(i=>f(i+1)).filter(x=>x<=n).map(x=>1+a[n-x]));
 ck(a[N]===k&&!a.slice(0,N).includes(k),'least exact lower-bound witness');
}
console.log('projected link clocks, 4096 Petersen fillings, five sharp lower-bound witnesses');
