'use strict';
const ok=(b,s)=>{if(!b)throw Error(s)};
const B=Array.from({length:8},(_,i)=>i), J=7, w=x=>((x&1)+((x>>1)&1)+((x>>2)&1));
for(const q of [1,2,4]){
 const d=B.map(x=>x===(q^7)?2:x===q?-2:0);
 for(const m of B){
  const a=d.reduce((s,x,k)=>s+(-1)**w(m&k)*x,0);
  ok(a===(w(m)%2===0?0:-4*(-1)**w(m&q)),'Walsh support');
 }
}
const rot=x=>((x<<1)&7)|(x>>2);
ok(B.every(x=>rot(x)%7===2*x%7&&rot(x^7)===(rot(x)^7)),'bit rotation');
function H(P){
 const arc=(i,j)=>{
  const v=i%7===j%7?i<j:[1,2,4].includes((j-i+7)%7);
  return P.some(p=>p.includes(i)&&p.includes(j))?!v:v;
 };
 ok(B.every(i=>B.every(j=>i===j||(arc(i,j)===arc(j^J,i^J)))),'converse');
 const D=Array.from({length:256},()=>Array(8).fill(0));
 for(const i of B)D[1<<i][i]=1;
 for(let m=1;m<256;m++)for(const i of B)if(D[m][i])for(const j of B)if(!(m>>j&1)&&arc(i,j))D[m|1<<j][j]+=D[m][i];
 return D.at(-1).reduce((a,b)=>a+b);
}
for(const a of B){const S=[1,2,4].filter((x,i)=>a>>i&1).map(x=>[x,x^7]);for(const z of [[],[[0,7]]])ok(H(S.concat(z))===657-4*w(a)**2,'physical mode count');}
for(const [p,order] of [[3,2],[5,4],[7,3],[17,8],[257,16],[641,64],[65537,32]]){
 let k=0,x=1;do{x=2*x%p;k++;}while(x!==1);
 ok(k===order,'arithmetic doubling order');
}
console.log('All marked cube switches, Walsh modes, and prime doubling clocks checked.');
