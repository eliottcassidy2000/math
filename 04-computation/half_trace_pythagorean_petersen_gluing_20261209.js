'use strict';
const a=require('node:assert/strict');
const E=[1,0,0,1], I=[1,0,0,-1], J=[0,1,1,0], C=[1,1,1,-1];
const add=(x,y)=>x.map((v,i)=>v+y[i]), sc=(n,x)=>x.map(v=>n*v);
const mul=(x,y)=>[x[0]*y[0]+x[1]*y[2],x[0]*y[1]+x[1]*y[3],x[2]*y[0]+x[3]*y[2],x[2]*y[1]+x[3]*y[3]];
const tau=x=>(x[0]+x[3])/2;
const p=x=>x.map(v=>(v%2+2)%2);
const W=mul(add(J,sc(-1,E)),add(I,sc(-1,E)));
a.equal(tau(W),1);a.deepEqual(p(W),[0,0,0,0]);a.deepEqual(p(sc(.5,mul(mul(C,W),C))),[0,0,0,0]);
const B=[E,I,J,mul(J,I)];
for(let i=0;i<4;i++)for(let j=0;j<4;j++)a.equal(tau(mul(B[i],B[j])),i===j?(i===3?-1:1):0);
let ker=0, H=0, O=0;
for(let t=0;t<16;t++){
 const X=[0,1,2,3].reduce((s,k)=>add(s,sc(t>>k&1,B[k])),[0,0,0,0]);
 if([...p(X),...p(sc(.5,mul(mul(C,X),C)))].every(v=>v===0))ker++;
 const [i,j,k,l]=[0,1,2,3].map(k=>t>>k&1);
 if((i+j-k-l)%2===0){H++;if((i+l)%2===0)O++}
}
a.equal(ker,2);a.equal(H,8);a.equal(O,4);
const rot=(x,k)=>((x<<k)|(x>>(5-k)))&31;
const A=(x,y)=>[rot(x,1)^rot(x,4)^y,rot(y,2)^rot(y,3)^x];
const parity=x=>x===0?0:1^parity(x&(x-1));
let sub=0,sup=0;
for(let x=0;x<32;x++){const [u,v]=A(x,x);if(u===v)sub++}
for(let x=0;x<32;x++)for(let y=0;y<32;y++)if(parity(x)===parity(y)){sup++;const [u,v]=A(x,y);a.equal(parity(u),parity(v));}
a.equal(sub,2);a.equal(sup,512);
for(let k=2;k<=25;k++){
 const x=2*k-1,y=2*k*(k-1),c=y+1,M=add(sc(x,I),sc(y,J));
 a.deepEqual(mul(M,M),sc(c*c,E));a.deepEqual(p(M),p(E));a.deepEqual(p(sc(.5,mul(mul(C,M),C))),p(J));
}
console.log('Two lattice kernel, perfect half trace, Petersen hulls, and tangent-leg projectors: PASS');
