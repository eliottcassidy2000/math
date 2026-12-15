const assert=require('node:assert/strict');
const irr=[0,3,7,11,19,37,67,131,283];
function mul(x,y,b){let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&(1<<b))x^=irr[b];}return z;}
const vec=n=>Array.from({length:1<<n},(_,i)=>i);
function cover(n,c){
  if(n===c)return [vec(n)];
  if(n<2*c){
    const b=n-c,L=c-b;
    const planes=vec(b).map(z=>vec(b).map(x=>x|(mul(x,z,b)<<b)));
    planes.push(vec(b).map(y=>y<<b));
    return planes.map(P=>P.flatMap(x=>vec(L).map(l=>(x<<L)|l)));
  }
  const b=n-c;
  return vec(b).map(z=>vec(c).map(x=>x|(mul(x,z,b)<<c))).concat(cover(b,c).map(P=>P.map(y=>y<<c)));
}
let tested=0;
for(let n=1;n<=8;n++)for(let c=1;c<=n;c++){
  const family=cover(n,c),size=Math.ceil(((1<<n)-1)/((1<<c)-1));
  assert.equal(family.length,size);
  assert.equal(new Set(family.flat()).size,1<<n);
  for(const B of family){
    const b=new Set(B);assert.equal(b.size,1<<c);
    for(let x of B) for(let y of B) assert.ok(b.has(x^y));
  }
  if(n%c===0) assert.equal(family.flat().filter(v=>v!==0).length,(1<<n)-1);
  tested++;
}
console.log({tested,threeSharedTwoPrivate:cover(4,2).length,fourSharedTwoPrivate:cover(5,2).length});
