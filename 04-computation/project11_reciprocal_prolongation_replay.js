// node project11_reciprocal_prolongation_replay.js
const assert=require("node:assert/strict");
function mod(x,p){return (x%p+p)%p;}
let tests=0;
for(const [p,J] of [[13,2],[17,10],[67,63]]){
  const z=Array.from({length:p},(_,i)=>i);
  assert.ok(z.every(x=>mod(x*x*x+J*x-J,p)));
  const O=[0,0,0],U=[1,0,0],B=[0,1,0];
  const add=(x,y)=>x.map((a,i)=>mod(a+y[i],p));
  const scale=(a,x)=>x.map(b=>mod(a*b,p));
  function mul(x,y){let c=[0,0,0,0,0];for(let i=0;i<3;i++)for(let j=0;j<3;j++)c[i+j]+=x[i]*y[j];for(let j=4;j>=3;j--){c[j-3]+=J*c[j];c[j-2]-=J*c[j];}return c.slice(0,3).map(x=>mod(x,p));}
  for(let a=1;a<p;a++)for(let b=0;b<p;b++)for(let c=0;c<p;c++){
    const inv=z.find(i=>mod(i*a,p)===1);
    const C=[[inv,0,0],[mod(-b*inv*inv,p),0,0],[mod((b*b-a*c)*inv**3,p),0,0]];
    const L=[C[0],add(C[1],scale(-1,mul(B,C[0]))),add(C[2],add(scale(-1,mul(B,C[1])),mul(mul(B,B),C[0])))];
    assert.ok(L.every((q,i)=>q[i]===mod((i===1?-1:1)*inv,p)&&q.slice(i+1).every(x=>x===0)));
    assert.deepEqual(add(scale(a,L[0]),O),U);
    assert.deepEqual(add(scale(a,L[1]),mul([b,a,0],L[0])),O);
    assert.deepEqual(add(scale(a,L[2]),add(mul([b,a,0],L[1]),mul([c,b,0],L[0]))),O);
    tests++;
  }
}
console.log({tests});