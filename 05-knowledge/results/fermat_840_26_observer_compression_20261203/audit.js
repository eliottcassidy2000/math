'use strict';
const assert = require('node:assert/strict');

const T=840, U=3271;
const P=[3,5,7,11,13,17,19,23,29,31,37,41,43,59,67,71,83,97,103,173,197,227,233,251,257,673];
const data=P.map(p=>{
 let x=65536%p, y=x, a=[];do{a.push(y);y=y*y%p}while(y!==x&&a.length<T);
 if(y!==x||T%a.length)throw Error(p);
 const sq=new Uint8Array(p);for(let i=0;i<p;i++)sq[i*i%p]=1;
 return {p,a,sq};
});
let masks=new Map(), singleton=new Map();
for(let u=1;u<=U;u++){
 const l=data.map(({p,a,sq})=>a.map(x=>1-sq[((2*u*x+1-u*u)%p+p)%p]));
 for(let j=0;j<T;j++){
  let m=0;for(let k=0;k<P.length;k++)m|=l[k][j%l[k].length]<<k;
  if(!m)throw Error("gap "+u+" "+j);
  if(!masks.has(m))masks.set(m,[u,j+5]);
 }
}
const vals=Array.from(masks.keys()), pop=m=>{let r=0;while(m){m&=m-1;r++}return r};
for(const m of vals)if(pop(m)===1)singleton.set(P[31-Math.clz32(m)],masks.get(m));
const mask=vals.filter(m=>pop(m)===1).reduce((s,m)=>s|m,0);
const left=vals.filter(m=>!(m&mask)).sort((a,b)=>pop(a)-pop(b));
const minimal=[];for(const m of left)if(!minimal.some(x=>(x&m)===x))minimal.push(m);
const opt=[];let best=27;
function dfs(ch,l){if(!l.length){let n=pop(ch);if(n<best){best=n;opt.length=0}if(n===best&&!opt.includes(ch))opt.push(ch);return}if(pop(ch)>=best)return;let m=l[0];while(m){let b=m&-m;m^=b;dfs(ch|b,l.filter(x=>!(x&b)));}}
dfs(mask,minimal);
assert.equal(masks.size,1536133);
assert.deepEqual([...singleton.keys()].sort((a,b)=>a-b),[257,673]);
assert.equal(minimal.length,939);
assert.equal(best,14);
assert.equal(opt.length,23);
const result={masks:masks.size,forced:[...singleton],remaining:left.length,best,opts:opt.map(x=>P.filter((p,i)=>x&(1<<i))), rows:minimal.map(m=>[P.filter((p,i)=>m&(1<<i)),masks.get(m)])};
console.log({masks:result.masks,forced:result.forced,minimum:best,optimalBanks:opt.length,irreducibleResidualRows:minimal.length});
const selected = [3,5,11,13,19,29,31,37,41,43,71,97,257,673];
const chosen = data.filter(x=>selected.includes(x.p));
const square = ({p,a,sq},u,j) => sq[((2*u*a[j%a.length]+1-u*u)%p+p)%p]===1;
function first(available, period, ceiling){
 for(let u=1;u<=ceiling;u++)for(let j=0;j<period;j++)if(available.every(d=>square(d,u,j)))return [u,j+5];
 return null;
}
assert.deepEqual(first(chosen,12,3272),[3272,5]);
const gcd=(a,b)=>b?gcd(b,a%b):a;
const lcm=(a,b)=>a*b/gcd(a,b);
assert.equal(chosen.reduce((a,d)=>lcm(a,d.a.length),1),12);
const clocks=[];
for(let d=1;d<=840;d++)if(840%d===0){
  if(first(data.filter(x=>d%x.a.length===0),d,3271)===null)clocks.push(d);
}
assert.deepEqual(clocks,[12,24,60,84,120,168,420,840]);
const eig=new Uint8Array(641);for(let i=0;i<641;i++)eig[i*i%641]=1;
assert.equal(65536%641,154);
assert.equal(154*154%641,640);
function with641(u, j, m){
 return !!eig[((2*u*m+1-u*u)%641+641)%641] && chosen.every(d=>square(d,u,j));
}
for(let u=1;u<=5554;u++){
 assert.equal(with641(u,1,640),false);
 for(let j=0;j<12;j++)assert.equal(with641(u,j,1),false);
}
assert.equal(with641(5555,10,1),true); // phase n=15 (mod 12), n≥7
assert.equal(62264n**2n+20449n**2n,65536n**2n+1n);
console.log({shortestClock:clocks[0],sufficientClocks:clocks,originalMaximumExcluded:3271,tailMaximumExcludedBy15Primes:5554,tailFirstLocalSurvivor:[5555,15]});
