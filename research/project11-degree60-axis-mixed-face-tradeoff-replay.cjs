const assert=require('node:assert/strict');
const mod=x=>(x%5+5)%5;
const choose=[[1],[1,1],[1,2,1],[1,3,3,1],[1,4,6,4,1]];
const sh=(u,t)=>u.map((_,i)=>mod(u.reduce((s,a,j)=>s+(j<i?0:a*choose[j][i]*t**(j-i)),0)));
const leading=x=>mod(x);
const eqs=[[2,4],[1,2],[1-4*2,2-4*4],[1-2*2,2-2*4]];
assert(eqs.every(([l,r])=>leading(l*4*3)===leading(r)));
for(let k=0;k<125;k++){
  const u=[0,k%5,Math.floor(k/5)%5,Math.floor(k/25)%5,3];
  for(let a=0;a<5;a++)for(let b=a+1;b<5;b++)for(let c=b+1;c<5;c++){
    const sa=sh(u,a),sb=sh(u,b),sc=sh(u,c);
    assert.equal(mod((b-a)*(sc[2]-sa[2])-(c-a)*(sb[2]-sa[2])),mod(6*3*(b-a)*(c-a)*(c-b)));
    assert.notEqual(mod(6*3*(b-a)*(c-a)*(c-b)),0);
  }
}
console.log('4 face equations, 1250 fixed-multiplier second-difference checks');
