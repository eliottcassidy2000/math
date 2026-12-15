const assert=require('node:assert/strict');
let counts=[];
for(const r of [1,2,3]){
 const d=1<<r,N=1<<d,irr=[0,0,7,0,19,0,0,0,283][d];
 function mul(x,y){let s=0;while(y){if(y&1)s^=x;y>>=1;x<<=1;if(x&N)x^=irr;}return s;}
 const sq=x=>mul(x,x),tr=x=>{let s=0;for(let i=0;i<d;i++){s^=x;x=sq(x);}return s;};
 const y=Array.from({length:N},(_,i)=>i).find(x=>(sq(x)^x)===1);
 let best=d,seen=new Map();
 for(let w=1;w<N;w++)if(tr(w)===1){
  let a=w,basis=[];for(let j=0;j<d;j++){basis.push(a);a=sq(a);}
  let coeff=-1;
  for(let v=0;v<N;v++){let s=0;for(let j=0;j<d;j++)if(v&(1<<j))s^=basis[j];if(s===mul(y,w)){coeff=v;break;}}
  assert(coeff>=0);
  let wt=0;for(let b=coeff;b;b>>=1)wt+=b&1;
  best=Math.min(best,wt);seen.set(coeff,w);
  let fP=0,fdiv=0;for(let j=0;j<d;j++)if((coeff>>j)&1){fP^=1<<((2*j)%d);if(j%2===0)fdiv^=1<<j;}
  assert.equal(fP^fdiv,1);
 }
 assert.equal(best,r);
 const target=Array.from({length:r},(_,j)=>1<<(1<<j)).reduce((x,y)=>x|y,0);
 assert(seen.has(target));counts.push({r,d,best,optimalWeightExample:seen.get(target)});
}
for(const p of [2,3,5])for(let r=1;r<=5;r++){
 const d=p**r,f=new Map(Array.from({length:r},(_,j)=>[p**j,1]));
 let v=new Map();for(const [j,k] of f){const z=j*p%d;v.set(z,((v.get(z)||0)+k)%p);if(j%p===0)v.set(j,((v.get(j)||0)+p-k)%p);}
 assert.equal(v.get(0),1);for(const [j,k] of v)if(j)assert.equal(k,0);
}
console.log(counts);
