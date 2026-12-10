#!/usr/bin/env node
'use strict';
const assert=require('node:assert/strict');
const R=(a,b=1)=>[BigInt(a),BigInt(b)],mul=([a,b],[c,d])=>[a*c,b*d],div=([a,b],[c,d])=>[a*d,b*c];
const add=([a,b],[c,d])=>[a*d+b*c,b*d],sub=(a,[b,c])=>add(a,[-b,c]),sq=a=>mul(a,a);
const cmp=([a,b],[c,d])=>a*d-b*c,gt=(a,b)=>cmp(a,b)>0n,eq=(a,b)=>cmp(a,b)===0n;
const one=R(1),A=R(9,20),b=R(89,100),r=R(22,25),rho=R(19,20),T=R(29,20);
assert(gt(mul(sub(one,sq(A)),sub(one,sq(b))),sq(mul(A,b))));
assert(gt(sq(r),div(sub(one,div(sq(b),R(2))),sub(one,sq(A)))));
assert(gt(div(b,R(2)),mul(r,A)));
const C=sub(mul(r,sub(one,A)),sub(one,b));
assert(eq(C,R(187,500)));
const d5=add(div(mul(C,sub(T,one)),R(5)),mul(T,sub(div(mul(r,A),R(2)),div(b,R(4)))));
assert(eq(d5,R(-373,200000)));
const f=R(197,192),v=R(51,320),tau=R(5,12),u=R(3837,800),w=R(719,800);
assert(gt(mul(sq(rho),sq(f)),mul(sq(tau),u)));
assert(gt(mul(mul(R(2),sq(rho)),mul(f,v)),mul(sq(tau),w)));
assert(gt(mul(sq(rho),sq(v)),R(0)));
assert(gt(sq(R(17,12)),R(2)));
const vb=add(R(1,25),R(27,320));
assert(gt(R(1,8),div(vb,R(4,3))));
assert(gt(R(7,32),sq(R(1,8))));
for(let k=2;k<=200;k++){
 const m=BigInt(k),d=1024n*m**6n;
 assert(d>512n*m**6n);
 assert(d>32n*m**4n);
 const a=R(1,4*k),b0=R(3,4);
 assert(gt(mul(sub(one,sq(a)),sub(one,sq(b0))),sq(mul(a,b0))));
 assert(gt(div(sq(b0),R(k)),sq(a)));
}
console.log(JSON.stringify({checkedK:199,lowEndpointAtD5:'-373/200000',highPolynomial:'three positive coefficients'}));
