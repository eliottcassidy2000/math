const assert=require('node:assert/strict');
for(let s=2;s<=512;s++){
 let a=0n,b=1n;
 for(let j=0;j<s;j++)[a,b]=[b,(a>>1n)^(a|b)];
 assert.equal(a,1n);
}
for(let s=2;s<=14;s+=2){
 const n=1<<(s-1), f=i=>((i<<2)^((i<<1)|i))&((1<<s)-1);
 let d=Array(n).fill(1n);
 for(let w=1;w<=80;w++){
  const count=d.reduce((a,b)=>a+b,0n);
  if(w>=s+1){
   const q=Math.floor(w/(s+1));
   const cap=(1n<<BigInt(w-q*(s+1)+s))*((1n<<BigInt(s+1))-1n)**BigInt(q);
   assert.ok(count<=cap);
  }
  const next=Array(n).fill(0n);
  for(let i=0;i<n;i++){const y=f(i);if(y<n){next[y]+=d[i];next[y^1]+=d[i];}}
  d=next;
 }
}
console.log("all pulse and fixed-strip checks passed");
