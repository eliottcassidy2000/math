'use strict';
const a=require('node:assert/strict');
const P=x=>x.length?x.flatMap((u,i)=>P(x.filter((_,j)=>i!==j)).map(y=>[u,...y])):[[]];
const labels=[0,1,2,3,4], all=P(labels);
const ij=labels.flatMap(i=>labels.slice(i+1).map(j=>[i,j])),free=ij.filter(([i,j])=>j>i+1);
const o=new Map(),reports=new Map(),nodes=new Map(),jkeys=new Map(), three=new Map(),fib=new Map();
const bin=(x,k)=>x>>k&1;
for(let b=0;b<64;b++){
 const u=[0,1,2].reduce((s,i)=>s+(bin(b,2*i)<<i),0);
 const v=[0,1,2].reduce((s,i)=>s+(bin(b,2*i+1)<<i),0);
 const d=[0,1,2].map(i=>bin(b,2*i)+2*bin(b,2*i+1)).sort().join('');
 const w=[Math.min(u,7-u),Math.min(v,7-v)].sort().join('');
 const f=(i,j)=>i<j?j===i+1?1:1-bin(b,free.findIndex(([k,l])=>k===i&&l===j)):1-f(j,i);
 const h=Math.min(...all.flatMap(p=>{
  const k=ij.reduce((s,[i,j],l)=>s+(f(p[i],p[j])<<l),0);return [k,1023^k];}));
 const key=w+':'+d+':'+h;fib.set(key,[...(fib.get(key)||[]),b]);
 for(const [M,k] of [[o,w],[reports,d],[nodes,h],[jkeys,w+':'+d],[three,w+':'+d+':'+h]])M.set(k,(M.get(k)||0)+1);
}
a.equal(o.size,10);a.equal(reports.size,20);a.equal(nodes.size,10);
a.deepEqual([...o.values()].sort((a,b)=>a-b),[4,4,4,4,8,8,8,8,8,8]);
console.log('wedge+report, wedge+report+node:',jkeys.size,three.size,'maximum combined fiber',Math.max(...three.values()));
const double=[...fib.values()].filter(v=>v.length===2);
const parity=x=>x===0?0:1^parity(x&(x-1));
const readers=Array.from({length:64},(_,m)=>m).filter(m=>double.every(([x,y])=>parity((x^y)&m)===1));
console.log('double fibers',JSON.stringify(double),'readers',JSON.stringify(readers));
a.equal(readers.length,0);
const marker=x=>bin(x,4)^(bin(x,1)&bin(x,5));
for(const [x,y] of double)a.equal(marker(x)^marker(y),1);
a.equal(jkeys.size,52);a.equal(three.size,59);a.equal(Math.max(...three.values()),2);
// At a quadrupling, prove the quotient-band transition by exhaustive local ranges.
for(const m of [4,16,64])for(let j=-9;j<=9;j++)for(let t=0;t<m/2;t++)for(let h=1-m/2;h<m/2;h++){
 const n=j*m+t+h, k=Math.floor(n/(4*m)),r=n-4*m*k;
 if(r<2*m)a.equal(k,Math.floor(j/4));
 if(j%4===3 || j%4===-1)a.equal(r>=2*m,true);
}
console.log('Board quotients and band transition: PASS');
