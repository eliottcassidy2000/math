// Exact interval certificate for the Erdős #23 Mantel-peel range.
"use strict";
const Q=1n<<40n, Y=3209n, H=1000n;
const check=(p,m)=>{if(!p)throw Error(m)};
function root(n) {
  if(n===0n)return 0n;
  let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));
  for(;;){const y=(x+n/x)/2n;if(y>=x)return x*x===n?x:x+1n;x=y;}
}
// Base = 3y/50 - 1/5 + 1/100*(4/5 - 1/(5y)).
const bDen=500n*Y*H, bNum=30n*Y*Y-96n*Y*H-H*H;
function quartic(z0,r1) {
  const q4=Q**4n, den=125n*H*q4;
  const num=2n*H*r1*Q**3n-200n*Y*z0**4n;
  return bNum*den+bDen*num<=0n;
}
function peel(z0,z1,r1,k0,k1) {
  const n=20n*z1*z1-2n*k0*Q+k0*k0;
  if(n<0n)return true; // infeasible k
  const s=root((n+19n)/20n);
  const den=500n*H*Q*Q;
  const num=8n*H*r1*Q+50n*Y*(-4n*z0*z0+4n*k1*s+k1*k1);
  return bNum*den+bDen*num<=0n;
}
function independent(z0,z1,r0,r1) {
  if(r0===0n)return false;
  const den=250n*H*r0*Q*Q;
  const num=4n*H*r0*r1*Q-100n*Y*r0*z0*z0
    +50n*Y*(Q/2n-r0)*(z1*z1-r0*r0);
  return bNum*den+bDen*num<=0n;
}
let steps=0, terminals=0, deepest=0;
function verify(z0,z1,r0,r1,k0,k1,depth) {
  steps++;deepest=Math.max(depth,deepest);
  if(r0>z1){terminals++;return;}
  if(r1>z1)r1=z1;
  if(quartic(z0,r1)||independent(z0,z1,r0,r1)||peel(z0,z1,r1,k0,k1)){terminals++;return;}
  check(depth<75, "Unresolved box");
  const dz=z1-z0,dr=r1-r0,dk=k1-k0;
  if(dz>=dr&&dz>=dk){const c=(z0+z1)/2n;verify(z0,c,r0,r1,k0,k1,depth+1);verify(c,z1,r0,r1,k0,k1,depth+1);}
  else if(dr>=dk){const c=(r0+r1)/2n;verify(z0,z1,r0,c,k0,k1,depth+1);verify(z0,z1,c,r1,k0,k1,depth+1);}
  else {const c=(k0+k1)/2n;verify(z0,z1,r0,r1,k0,c,depth+1);verify(z0,z1,r0,r1,c,k1,depth+1);}
}
check(quartic(Q/4n,Q/4n), "quartic transition");
verify(0n,Q/4n,0n,Q/4n,0n,Q,0);
console.log(JSON.stringify({steps,terminals,deepest}));
