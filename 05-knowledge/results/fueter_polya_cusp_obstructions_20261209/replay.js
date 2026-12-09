"use strict";
const ok=(x,s)=>{if(!x)throw Error(s);};
function v(a,p){if(a===0n)return Infinity;let t=0;while(a%p===0n){t++;a/=p;}return t;}
let tests=0;
for(const k of [3n,5n,7n,9n]){
 for(let D=1n;D<=27n;D++)for(let x=-16n;x<=16n;x++)for(let y=-16n;y<=16n;y++){
  if(!x&&!y)continue;
  const a=x**k+3n*y**k, j=v(a,3n)-Number(k)*v(D,3n);
  ok(((j%Number(k))+Number(k))%Number(k)<=1,"3-adic value");
  tests++;
 }
}
const lead=(x,y,p)=>((x*x-2*y*y)*(x*x-3*y*y)*(x*x-6*y*y))%p;
for(let p=5;p<=997;p++){if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))continue;
 ok(Array.from({length:p},(_,x)=>x).some(x=>lead(x,1,p)===0),"intersective form");
}
console.log({threeAdicTests:tests, intersectivePrimesThrough:997});
