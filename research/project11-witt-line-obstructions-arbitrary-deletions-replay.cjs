const assert=require('node:assert/strict');
const irr=[0,3,7,11,19,37,67,131,283];
function mul(x,y,b){let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&(1<<b))x^=irr[b];}return z;}
function all(n){
 const out=new Map();
 for(let x=1;x<1<<n;x++)for(let y=x+1;y<1<<n;y++){
  const L=[x,y,x^y].sort((a,b)=>a-b);out.set(L.join(','),L);
 }
 return [...out.values()];
}
function cap(n,t){
 if(n===3)return t===1?[[1,2,3]]:all(3).filter(L=>!L.includes(1));
 const b=n-2, lines=[];
 for(let a=0;a<1<<b;a++)for(let u=0;u<t;u++){
  lines.push([1,2,3].map(x=>x|((mul(a,x,b)^((x&2)?u:0))<<2)));
 }
 return lines.concat(cap(b,t).map(L=>L.map(x=>x<<2)));
}
let checks=0;
for(const n of [3,5,7]){
 const M=(1<<n)-1,R=(M-1)/2, lines=all(n);
 const orbit=new Set();
 for(let a=1;a<=M;a++)orbit.add([1,2,3].map(x=>mul(a,x,n)).sort((x,y)=>x-y).join(','));
 assert.equal(orbit.size,M);
 const tally=Array(M+1).fill(0);
 for(const L of orbit)for(const x of L.split(',').map(Number))tally[x]++;
 assert(tally.slice(1).every(x=>x===3));
 for(const t of [1,2]){
  const P=cap(n,t), omit=new Set(P.map(L=>L.slice().sort((a,b)=>a-b).join(',')));
  assert.equal(P.length,omit.size);
  const chosen=lines.filter(L=>!omit.has(L.join(','))),cnt=Array(M+1).fill(0);
  for(const L of chosen)for(const x of L)cnt[x]++;
  assert(Math.min(...cnt.slice(1))===R-t);
  assert.equal(chosen.length,((R-t)*M+2*(3-t))/3);
  checks+=M;
 }
}
console.log({pointChecks:checks,checkedDimensions:[3,5,7]});
