const assert=require("node:assert/strict");
const pop=x=>{let z=0;while(x){x&=x-1;z++;}return z;};
const periods=(w,k)=>Array.from({length:k},(_,i)=>{for(let p=1;p<=w.length;p*=2)if(w.every((x,t)=>!((x^w[(t+p)%w.length])>>i&1)))return Math.log2(p);});
function standard(t,k){const g=t^(t>>1);return ((g>>(k-1))&1)|((g&((1<<(k-1))-1))<<1);}
let kCount=[];
for(let k=2;k<=4;k++){
 const n=1<<k,w=[0],want=[...Array.from({length:k-1},(_,i)=>i+2),k].join(",");
 let total=0,min=0,one=0;const hist=new Map();
 function advance(seen){
  const last=w.at(-1);
  if(w.length===n){
   if(pop(last)!==1)return;
   total++;const raw=periods(w,k),order=raw.map((p,i)=>[p,i]).sort((a,b)=>a[0]-b[0]);
   assert(order.every(([p],i)=>p>=Math.min(k,i+2)));
   if(order.map(([p])=>p).join(",")===want){
    min++;
    const chosen=order.at(-1)[1],others=order.slice(0,-1).map(([,i])=>i);
    const perm=x=>(x>>chosen&1)|others.reduce((a,b,i)=>a|((x>>b&1)<<(i+1)),0);
    const v=w.map(perm);
    assert(Array.from({length:n},(_,t)=>t).some(s=>v.every((x,t)=>x===(standard((t+s)%n,k)^standard(s,k)))));
   }
   if(raw.filter((p,i)=>p>i+1).length===1){one++;assert.equal(raw[0],k);}
   return;
  }
  for(let i=0;i<k;i++){const v=last^(1<<i);if(seen&(1<<v))continue;w.push(v);advance(seen|(1<<v));w.pop();}
 }
 advance(1);kCount.push([k,total,min,one]);
}
for(let k=2;k<=16;k++){
 const n=1<<k;
 const G=Array.from({length:n},(_,t)=>standard(t,k));
 assert.equal(new Set(G).size,n);
 assert.equal(periods(G,k).join(","),[k,...Array.from({length:k-1},(_,i)=>i+2)].join(","));
}
console.log(kCount);
