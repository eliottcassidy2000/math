const assert=require('node:assert/strict');
const parts=k=>k===0?[[]]:parts(k-1).flatMap(p=>[...p.map((_,i)=>p.map((b,j)=>i===j?[...b,k-1]:b)),[...p,[k-1]]]);
const words=(k,h)=>k?words(k-1,h).flatMap(a=>Array.from({length:h},(_,i)=>[...a,i+1])):[[]];
function row(k,p,w){
 let a=Array(1<<k).fill(0n);a[0]=1n;
 for(const B of p){const b=a.slice();for(let z=0;z<a.length;z++)if(a[z])for(const i of B)b[z|(1<<i)]+=a[z]*BigInt(w[i]);a=b;}
 const lab=w.map((_,i)=>p.findIndex(B=>B.includes(i)));
 return {val:a.reduceRight((n,c)=>(n<<16n)+c,0n),p,w,lab};
}
const refine=(A,B)=>A.p.every(b=>b.every(i=>B.lab[i]===B.lab[b[0]]));
function expected(A,B){
 if(!refine(A,B)&&!refine(B,A))return false;
 if(!refine(A,B))[A,B]=[B,A];
 const k=A.w.length;
 if(A.w.some((w,i)=>(w+B.w[i])%2))return false;
 if(A.p.length===B.p.length){
   return A.p.filter(b=>b.some(i=>A.w[i]!==B.w[i])).length<=1;
 }
 if(A.p.length!==B.p.length+1)return false;
 let h=B.p.findIndex(b=>new Set(b.map(i=>A.lab[i])).size===2);
 for(let i=0;i<k;i++){
   if(B.lab[i]!==h&&A.w[i]!==B.w[i])return false;
   for(let j=i+1;j<k;j++)if(B.lab[i]===h&&B.lab[j]===h&&A.lab[i]!==A.lab[j])
     if((A.w[i]+B.w[i])*(A.w[j]+B.w[j])!==2*A.w[i]*A.w[j])return false;
 }
 return true;
}
let checks=0,cross=0;
for(const [k,h] of [[2,12],[3,4]]){
 const pool=parts(k).flatMap(p=>words(k,h).map(w=>row(k,p,w)));
 const targets=new Set(pool.map(v=>2n*v.val));
 for(let i=0;i<pool.length;i++)for(let j=i;j<pool.length;j++){
   const A=pool[i],B=pool[j],actual=targets.has(A.val+B.val);
   assert.equal(actual,expected(A,B));checks++;
   if(actual&&A.p.length!==B.p.length)cross++;
 }
}
console.log(checks+' exact midpoint checks with '+cross+' cross-partition progressions.');