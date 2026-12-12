import assert from 'node:assert/strict';
for(let m=0;m<=18;m++){
  let V=0,E=0;for(let a=0;a<=m;a++)for(let b=a;b<=m;b++){V++;if(a<b)E++;if(b<m)E++;}
  assert.equal(E-V+1,m*(m-1)/2);
}
const signs=new Set(),N=12;
for(let x=-3*N+1;x<3*N;x++)for(let y=-3*N+1;y<3*N;y++){
  if(x%N===0||y%N===0||x===y||Math.abs(x-y)===N||Math.abs(x-y)===5*N)continue;
  signs.add([Math.floor(x/N),Math.floor(y/N),Math.sign(x-y),Math.sign(Math.abs(x-y)-N),Math.sign(Math.abs(x-y)-5*N)].join());
}
assert.equal(signs.size,54);
const traces=[];
for(let m=0;m<=5;m++){
  const keys=new Set(); for(let n=0;n<6**m;n++){
    const w=Array.from({length:m},(_,i)=>Math.floor(n/6**i)%6);
    const rem=new Set(w.map((_,i)=>i));let canon="";
    while(rem.size){
      let t=-1;for(const a of rem){
        if([...rem].some(b=>b<a&&[0,1,5].includes((w[a]-w[b]+6)%6)))continue;
        if(t<0||w[a]<w[t])t=a;
      }rem.delete(t);canon+=w[t];
    }keys.add(canon);
  }traces.push(keys.size);
}
assert.deepEqual(traces,[1,6,27,110,429,1638]);
console.log({graphChecks:19,exactTwoPageChambers:signs.size,traces});
