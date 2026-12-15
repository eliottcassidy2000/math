const assert=require('node:assert/strict');
const mod=(x,p)=>(x%p+p)%p;
const pow=(x,n,p)=>{let a=1;while(n--)a=a*x%p;return a;};
const inv=(x,p)=>pow(mod(x,p),p-2,p);
const pad=(p,r,L)=>{
 let c=[1];for(let k=1;k<=r;k++)c.push(mod(c[k-1]*(r-k+1)*inv(k*(2*r-k+1),p),p));
 const a=Array(r+1).fill(0);
 for(let i=0;i<=r;i++)for(let j=0;j<=r;j++)if((i+j)%2===0){
   const n=(i+j)/2;a[r-n]=mod(a[r-n]+(-1)**i*c[i]*c[j]*pow(L,n,p),p);
 }return a.join(',');
};

let checked=0,axisPairs=0;
for(const p of [5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61]){
 for(let r=1;2*r+1<p;r++){
   const docs=new Set(Array.from({length:p-1},(_,i)=>pad(p,r,i+1)));
   for(const s of docs){
     const c=s.split(',').map(Number),reversed=c.slice().reverse().map(n=>mod(n*inv(c[0],p),p)).join(',');
     assert.equal(docs.has(reversed),r<=2,[p,r,s]);
     checked++;axisPairs+=docs.has(reversed);
   }
 }
}
console.log({checked,axisPairs});
