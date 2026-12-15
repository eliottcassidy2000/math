const assert=require('node:assert/strict');
let total=0;
for(const p of [3,5,7,11,13]){
  const d=(p-1)/2, m=d+1, mods=Array.from({length:p},(_,a)=>{
    const out=[1];for(let j=1;j<p;j++)out.push(out[j-1]*a%p);return out
  });
  const expected=new Set();
  for(let a=1;a<p;a++)for(const n of [2,m]){
    const occ=Array(p-1).fill(0);
    const coset=mods[p-a][d]===1?p-1:1;
    for(let x=1;x<p;x++)if(mods[(x-a+p)%p][d]===coset)occ[x-1]=n===2?2:1;
    occ[a-1]=n===2?1:m;expected.add(occ.join(','));
  }
  const actual=new Set(),counts=[],moments=Array(p).fill(0);
  let subtotal=0,max=0;
  function go(a,rem){
    if(a===p){
      if(rem)return;
      subtotal++;
      let t=1;while(t<p && moments[t]%p===0)t++;
      if(t===p){assert.equal(counts.filter(c=>c>0).length,1);return}
      if(t>=d)actual.add(counts.join(','));
      max=Math.max(max,t);return;
    }
    for(let n=(a===p-1?rem:0);n<=rem;n++){
      counts.push(n);for(let j=1;j<p;j++)moments[j]+=n*mods[a][j];
      go(a+1,rem-n);
      counts.pop();for(let j=1;j<p;j++)moments[j]-=n*mods[a][j];
    }
  }
  go(1,p);
  assert.equal(max,d);
  assert.equal(actual.size,expected.size);
  for(const x of actual)assert(expected.has(x),[p,x]);
  total+=subtotal;
  console.log({p,subtotal,extremizers:actual.size});
}
console.log({total});