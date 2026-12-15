const assert=require('node:assert/strict');
function linear(L,q,o){
 if(L<2)return true;
 if(L===2)return !!(q(o)||q(o+1));
 if(q(o+1))return linear(L-2,q,o+2);
 return !!(q(o)&&q(o+2))&&linear(L-3,q,o+3);
}
function circular2(n,query){
 if(n===3){const p=query(0,1);return !!query(p?2:0);}
 if(n%3){
  const x=Array.from({length:n},(_,i)=>query(i));return x.every((v,i)=>v||x[(i+1)%n]);
 }
 if(!query(0,1))return !!query(0)&&linear(n-2,query,2);
 if(!query(2,n-1))return !!query(2)&&linear(n-4,query,3);
 if(query(0,2))return false;
 const x=query(2); // x2=0: force x3; x2=1: force x_(n-2)
 if(!query(x?n-2:3))return false;
 return linear(n-5,query,x?3:4);
}
function twoOnes(x,n,read,offset=0){
 if(n<2)return false;
 if(read(offset,offset+1)){
   for(let j=2;j<n;j++)if(read(offset+j))return true;
   return false;
 }
 if(read(offset))return true;
 return twoOnes(x,n-2,read,offset+2);
}
let checks=0;
for(let n=2;n<=15;n++){
 let worst=0,worst2=0;
 for(let x=0;x<1<<n;x++){
  let count=0;
  const q=(...indices)=>{count++;return indices.reduce((s,i)=>s^((x>>i)&1),0);};
  const b=Array.from({length:n},(_,i)=>(x>>i)&1);
  assert.equal(circular2(n,q),b.every((v,i)=>v||b[(i+1)%n]));worst=Math.max(worst,count);
  if(n%2){count=0;assert.equal(twoOnes(x,n,q),b.reduce((a,b)=>a+b,0)>=2);worst2=Math.max(worst2,count);}
  checks++;
 }
 assert.equal(worst,n-(n%3===0?1:0));
 if(n%2)assert.equal(worst2,n-1);
}
console.log({checks});
