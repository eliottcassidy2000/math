const assert=require('node:assert/strict');
const mod=(x,n)=>((x%n)+n)%n;
function mixedSeed(N,Z,W,U) {
  if ((Z&1)!==(W&1)||(Z&1)!==(U&1))return null;
  const h=Array.from({length:N-1},(_,j)=>j+1).find(h=>mod(h-2*Z+2*U-W,8)===0);
  if(h===undefined)return null;
  let counts;
  for(let b=0;b<=N-h&&!counts;b++)for(let c=0;c<=h&&!counts;c++){
    if((b===0||b===N-h)&&(c===0||c===h))continue;
    if(mod(h+4*b-W,8)||mod(h+12*(b+c)-2*U+W,16)||mod(h+2*(b+c)-Z,4))continue;
    counts=[N-h-b,h-c,b,c];
  }
  assert(counts,[N,Z,W,U,h]);
  const r=counts.flatMap((n,i)=>Array(n).fill(i));
  const slots=[...new Set(r)].slice(0,3).map(u=>r.indexOf(u));
  const sum=(a,n)=>a.reduce((s,t)=>s+t**n,0);
  const A=(Z-sum(r,1))/4,B=(W-sum(r,2))/8,C=(U-sum(r,3))/4;
  assert(Number.isInteger(A)&&Number.isInteger(B)&&Number.isInteger(C)&&mod(B-C,2)===0);
  for(let x=0;x<8;x++)for(let y=0;y<8;y++){
    const t=[x,y,mod(A-x-y,8)];
    if(mod(t.reduce((s,v,i)=>s+(r[slots[i]]+2)*v,0)-B,4))continue;
    if(mod(t.reduce((s,v,i)=>{const u=r[slots[i]];return s+(3*u*u+4*u)*v},0)-C,8))continue;
    const out=r.slice();
    for(let i=0;i<3;i++)out[slots[i]]+=4*t[i];
    assert(mod(sum(out,1)-Z,32)===0&&mod(sum(out,2)-W,32)===0&&mod(sum(out,3)-U,32)===0);
    return out;
  }
  throw Error('No linear correction');
}
for(const N of [8,9]){
  let hit=0,miss=0;
  for(let Z=0;Z<32;Z++)for(let W=Z%2;W<32;W+=2)for(let U=Z%2;U<32;U+=2){
    const seed=mixedSeed(N,Z,W,U);
    if(seed)hit++;else miss++;
  }
  assert.equal(hit,N===8?7168:8192);assert.equal(miss,N===8?1024:0);
  console.log({N,hit,miss});
}
assert.equal(mixedSeed(8,0,4,2),null);
assert(mixedSeed(9,0,4,2));
