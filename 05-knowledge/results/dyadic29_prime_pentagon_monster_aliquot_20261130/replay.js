'use strict';
const A=require('node:assert/strict');
function s(n){let z=0;for(let d=1;d*d<=n;d++)if(n%d===0){z+=d;if(d*d!==n)z+=n/d;}return z-n;}
function val(x){let k=0;while(x%2===0){x/=2;k++;}return [x,k];}
A.deepEqual([-7,5,-1].map(x=>(x*x-29)/4),[5,-1,-7]);
A.deepEqual([val(3*7-1)[0],val(3*5+1)[0],val(3*5-1)[0]],[5,1,7]);
for(let A0=1;A0<=2**18;A0*=2)for(let p=2;p<=500;p++){
 let D=p*p+A0,q=(D-1)/A0;if(Number.isInteger(q)&&(q*q-D)/A0===p)A.deepEqual([A0,D,p,q],[4,29,5,7]);
}
let rows=[[[5,7,11,17,13],[-1,1,1,1,1],[65,19,1,0]],
 [[7,11,17,13,19],[1,1,1,-1,-1],[91,21,11,1,0]],
 [[11,17,13,19,29],[1,1,-1,1,1],[143,25,6,6]]];
for(let [v,e,w] of rows){
 let c=0,K=0;
 for(let i=0;i<v.length;i++){let [q,k]=val(3*v[i]+e[i]);A.equal(q,v[(i+1)%v.length]);c=3*c+2**K*e[i];K+=k;}
 A.equal(K,8);A.equal(c,v[0]*(2**K-3**v.length));A.equal(c,w[0]);
 for(let i=1;i<w.length;i++)A.equal(s(w[i-1]),w[i]);
 console.log('Pentagon',v.join(' '),'aliquot path',w.join(' '));
}
A.equal(s(13**2),14);
let B=[2,3,5,7,11,13,17,19,23,31,47],M=[...B,29,41,59,71],E=[];
for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++){
 let p=B[i],q=B[j],z=s(p*q);if(M.includes(z)&&!B.includes(z))E.push([p,q,z]);
}
A.deepEqual(E,[[5,23,29],[11,17,29],[11,47,59],[17,23,41],[23,47,71]]);
let [a,b,c,d]=[11,17,23,47];
A.equal((a*b)*(c*d),(b*c)*(d*a));A.equal(s(a*b)+s(c*d),100);A.equal(s(b*c)+s(d*a),100);
A.equal(s(a*b)*s(c*d)-s(b*c)*s(d*a),(a-c)*(d-b));
let cen=new Map([[17,2856],[47,94],[23,552]]);
for(let [p,q,z] of E)A((cen.has(p)&&cen.get(p)%q!==0)||(cen.has(q)&&cen.get(q)%p!==0));
let w=[22,14,10,8,7,1];for(let i=1;i<w.length;i++)A.equal(s(w[i-1]),w[i]);
console.log('Unique closed support square, five forbidden element-order sources, and actual element-order aliquot chain.');
let exps=[5,7,3,4,1,2,0,0,0,0,0,1,1,1,1];
let order=M.reduce((z,p,i)=>z*BigInt(p)**BigInt(exps[i]),1n);
function v(x,j){let k=0n;while(x%j===0n){x/=j;k++;}return Number(k);}
let labels=[4,2,5,3,7,13];A.deepEqual(labels.map(p=>v(order,BigInt(p))),[2,5,3,7,4,2]);
A.deepEqual(labels.map(p=>v(order/2n,BigInt(p))),[2,4,3,7,4,2]);
A.deepEqual(labels.map(p=>v(order/22n,BigInt(p))),[2,4,3,7,4,2]);
let Jexp=exps.map((e,i)=>e-Number(M[i]===2||M[i]===11)),J=order/22n;
const sig=(e)=>e.reduce((z,a,i)=>z*((BigInt(M[i])**BigInt(a+1)-1n)/(BigInt(M[i])-1n)),1n);
const S0=sig(Jexp), S11=sig(Jexp.map((e,i)=>e+Number(M[i]===11))),S2=sig(Jexp.map((e,i)=>e+Number(M[i]===2)));
A.equal( S11-11n*S0, 31n*(S2-2n*S0) );
A.equal(Jexp.reduce((a,b)=>a+b),24);A(J>0n);
console.log('Published-support valuation clock and exact normalized aliquot sensitivity checked.');
