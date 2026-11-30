'use strict';
const assert=require('node:assert/strict');
const pop=x=>31-Math.clz32(x&-x);
const pairs=n=>Array.from({length:n},(_,i)=>Array.from({length:n-i-1},(_,j)=>[i,i+j+1])).flat();
const P=pairs(5);
function board(m){const a=new Int32Array(8); P.forEach(([i,j],b)=>{if(m>>b&1)a[j]|=1<<i;else a[i]|=1<<j;});return a;}
function permutations(a){return a.length===0?[[]]:a.flatMap((i,j)=>permutations(a.filter((_,k)=>k!==j)).map(t=>[i,...t]));}
const perms=permutations([0,1,2,3,4]),reps=new Set();
for(let m=0;m<1024;m++){
  const a=board(m);
  let strong=true;
  for(let s=1;s<31;s++){
    let edges=0;
    for(let t=s;t;t&=t-1)edges|=a[pop(t)];
    if(!(edges&~s)){strong=false;break;}
  }
  if(strong)reps.add(Math.min(...perms.map(p=>P.reduce((m,[i,j],b)=>m+((a[p[j]]>>p[i]&1)<<b),0))));
}
assert.deepEqual([...reps],[8,10,12,40,41,76]);
const dp=new Int32Array(2048);
function H(a){
  dp.fill(0);
  for(let i=0;i<8;i++)dp[(1<<i)*8+i]=1;
  for(let s=1;s<255;s++)for(let t=s;t;t&=t-1){
    const i=pop(t),h=dp[s*8+i];
    if(h)for(let u=a[i]&~s;u;u&=u-1)dp[(s|u&-u)*8+pop(u)]+=h;
  }
  return dp.subarray(2040).reduce((a,b)=>a+b,0);
}
const minima=[];
for(const m of reps){
  const base=board(m),a=new Int32Array(8);let low=40320;
  for(let i=0;i<3;i++)base[5+i]=1<<(5+(i+1)%3);
  for(let x=1;x<32767;x++){
    a.set(base);
    for(let i=0;i<5;i++)for(let j=0;j<3;j++){
      if(x>>(3*i+j)&1)a[i]|=1<<(5+j);else a[5+j]|=1<<i;
    }
    const h=H(a);
    low=Math.min(low,h);
    if(m===10&&x===8)assert.equal(h,51);
  }
  minima.push(low);
}
assert.deepEqual(minima,[53,51,65,87,77,105]);
console.log({reps:[...reps],minima});
