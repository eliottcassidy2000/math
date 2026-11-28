"use strict";
const assert=require("node:assert/strict");
const {prep,decode}=require("../chanpak_crossing_switch_wheel_20261128/replay.js");
const M=32768n, C=prep(M), mod=x=>(x%M+M)%M;
const root=decode(2n**BigInt(6*C.K+20),M,127n,C).h;
const choose=(h,u)=>{
  const R=128n*u-1n;
  const L=decode(h**3n,M,R,C).h;
  assert(h**3n<L && L+3n<(h+1n)**3n);
  assert.equal(mod(L),R);
  return L;
};
let u=1n;
for(let j=0;j<64;j++){
  choose(root,u);
  u=(u*(-125n)%256n+256n)%256n;
}
assert.equal(u,1n);
let h=root;
for(let j=0;j<2;j++){
  u=(u*(-125n)%256n+256n)%256n;
  const L=choose(h,u);
  assert.equal(mod(h**3n),mod(L+(mod(h)%128n===1n?2n:0n)));
  h=L+2n;
}
console.log({phaseShells:64,nestedDepth:2,rootBits:root.toString(2).length});
