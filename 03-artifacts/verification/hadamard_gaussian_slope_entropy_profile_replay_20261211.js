const assert=require('node:assert/strict');
let fixtures=[3,9,25,69,177,453,1121,2733];
for(let Q=4;Q<=8192;Q*=2){
  const by=[];
  for(let r=1;r<Q;r+=2){
    let res=Q,best=Q,count=0;
    for(let a=1;a<Q;a++){
      res-=r;if(res<0)res+=Q;
      if(res<best){best=res;if(a%2===1)count++;if(best===1)break;}
    }
    by.push(count);
  }
  const total=by.reduce((a,b)=>a+b,0),sorted=by.slice().sort((a,b)=>b-a);
  if(fixtures.length)assert.equal(total,fixtures.shift());
  const entropy=sorted.reduce((s,n)=>{const p=n/total;return s-p*Math.log(p)},0)/Math.log(Q);
  const profile=[.25,.5,.75].map(t=>sorted.slice(0,Math.floor(Q**t)).reduce((a,b)=>a+b,0)/total);
  console.log(Q,total,entropy.toFixed(5),profile.map(x=>x.toFixed(5)).join(","));
}