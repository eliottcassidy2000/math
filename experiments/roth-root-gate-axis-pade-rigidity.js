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
let checked=0,extreme=0;
for(const p of [5,7,11,13,17,19]){
 for(let r=1;r<=4&&2*r<p;r++){
  const series=new Set(Array.from({length:p-1},(_,i)=>pad(p,r,i+1)));
  const visit=(R,a)=>{
    if(R.length===r){
      let Q=[1];for(const b of R){const D=Array(Q.length+1).fill(0);for(let i=0;i<Q.length;i++){D[i]=mod(D[i]-b*Q[i],p);D[i+1]=mod(D[i+1]+Q[i],p);}Q=D;}
      const v=R.map(a=>mod(pow(a,3,p)*pow(R.reduce((s,b)=>b===a?s:mod(s*(a-b),p),1),2,p),p));
      const is=v.every(x=>x===v[0]);
      assert.equal(is,series.has(Q.join(',')),[p,R,Q,v]);
      checked++;extreme+=is;return;
    }
    for(let j=a;j<p;j++)visit([...R,j],j+1);
  };visit([],1);
 }
}
console.log({checked,extreme});
