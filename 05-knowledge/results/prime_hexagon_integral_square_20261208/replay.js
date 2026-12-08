'use strict';
const assert=(x)=>{if(!x)throw new Error('failed assertion')};
const gcd=(a,b)=>b?gcd(b,a%b):a;
for(let a=1;a<=20;a++)for(let b=1;b<=20;b++){
  let intersection=0;
  for(let x=0;x<a*b;x++) if(x%a===0&&x%b===0)intersection++;
  assert(intersection===gcd(a,b));
}
function words(s){if(!s.length)return [''];return [...new Set([...s].flatMap((x,i)=>words(s.slice(0,i)+s.slice(i+1)).map(w=>x+w)))];}
function adjacency(s){return words(s).map(w=>[...w].reduce((a,x,i)=>a+(i>0&&x!==w[i-1]?1:0),0)).sort().join('');}
assert(adjacency('235')==='222222'); assert(adjacency('2233')==='112233');
for(const m of [2,3,4,6,8,12,18,24,30,36,60,120,630,3150]){
 let rad=1;for(let p=2;p<=m;p++)if(m%p===0&&Array.from({length:p-2},(_,i)=>i+2).every(i=>p%i!==0))rad*=p;
 const bit=i=>gcd(m,Math.abs((i-1)*(i+1)))===1;
 const periods=Array.from({length:m},(_,i)=>i+1).filter(t=>{
    for(let i=0;i<m;i++)if(bit(i)!==bit((i+t)%m))return false;
    return true;
 });
 assert(periods[0]===rad);
}
console.log('Intersection indices, shuffle wiring, and least wheel periods pass.');
