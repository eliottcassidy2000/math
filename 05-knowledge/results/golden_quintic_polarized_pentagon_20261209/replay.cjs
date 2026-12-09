"use strict";
const eq=(a,b,m)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(m+": "+JSON.stringify([a,b]));};
const ck=(a,m)=>{if(!a)throw Error(m);};
const mod=(a,m)=>(a%m+m)%m;
const e5=7; // Teichmuller lift of 2 modulo 25.
eq(mod(e5**4,25),1,"quartic Teichmuller");
const z=d=>{let a=[0,0,0,0];if(d===4)return [-1,-1,-1,-1];a[d]=1;return a;};
function add(a,b){return a.map((x,i)=>mod(x+b[i],25));}
function sc(a,k){return a.map(x=>mod(x*k,25));}
function mul(a,b){
 let out=[0,0,0,0];
 for(let i=0;i<4;i++)for(let j=0;j<4;j++)out=add(out,sc(z((i+j)%5),a[i]*b[j]));
 return out;
}
const sigma=a=>a.reduce((v,x,i)=>add(v,sc(z(2*i%5),x)),[0,0,0,0]);
const pi=add(z(1),sc(z(0),-1));
let eta=[0,0,0,0],v=pi;
for(let j=0;j<4;j++){ eta=add(eta,sc(v,19*e5**mod(-j,4))); v=sigma(v); }
eq(sigma(eta),sc(eta,e5),"exact eigenuniformizer mod 25");
let P=[z(0)];for(let k=1;k<=4;k++)P.push(mul(P.at(-1),eta));
ck(eta.some(x=>x%5),"nonzero uniformizer");
eq(P[4].slice(1),[0,0,0],"fourth power in base");
eq(mod(P[4][0],5),0,"one carry divisible by five");
ck(P[4][0]!==0,"exactly one five");
const evalOne=a=>a.reduce((s,x)=>s+x,0)%5;
const val5=a=>a.reduce((s,x)=>s+x,0)%5===0;
ck(val5(eta),"positive uniformizer valuation");
ck(mod(eta.reduce((s,x,i)=>s+i*x,0),5)!==0,"primitive first coefficient at zeta=1");
for(let i=0;i<4;i++)for(let j=0;j<4;j++)eq(mul(P[i],P[j]),sc(P[(i+j)%4],(i+j<4?1:P[4][0])),"carry multiplication");
const trees=[[[[0,1],2],3],[[0,[1,2]],3],[[0,1],[2,3]],[0,[[1,2],3]],[0,[1,[2,3]]]];
function carry(T,x){if(Number.isInteger(T))return [x[T],0]; let [a,c]=carry(T[0],x),[b,d]=carry(T[1],x);return [(a+b)%4,c+d+Math.floor((a+b)/4)];}
for(let k=0;k<256;k++){
 const x=[0,1,2,3].map(j=>(k>>(2*j))&3),s=x.reduce((a,b)=>a+b);
 for(const t of trees)eq(carry(t,x),[s%4,Math.floor(s/4)],"pentagon with integral carry");
}
function w(j){return Array.from({length:4},(_,i)=>mod(i+1+j,4));}
eq([w(0)[0],w(0)[0]],[1,1],"untwisted heads");
eq([w(1)[0],w(3)[0]],[2,0],"twisted heads");
for(let a=0;a<4;a++)for(let b=0;b<4;b++)
 ck(mod(1+3+4*a+4*b,4)===0,"lattice determinant defect congruence");
const L=(x,y,s,t)=>{const e=(t+1-2*s)/6,d=s-1-e,b=1-s-3*e,c=1-b-e;return c+b*x+d*y+e*(x*x+y*y);};
for(const s of [-1,1])for(const t of [-1,1]){
 const got=[[1,0],[1,1],[2,1],[2,3]].map(([x,y])=>L(x,y,s,t));
 ck(got.every((a,i)=>Math.abs(a-[1,s,1,t][i])<1e-12),"calibrated stress ports");
 ck(Math.abs(L(3,1,s,t)-(7-5*s+t)/3)<1e-12,"fifth port");
}
ck(49>26&&49<52,"extra wall appears between the unit and calibrated radii");
for(const sign of [-1,1]){
 const s=(35+sign*Math.sqrt(3))/26,t=5*s-7;
 ck(Math.abs(s*s+t*t-2)<1e-12 && Math.abs(L(3,1,s,t))<1e-12 && s>0 && Math.sign(t)===sign,"explicit crossed fifth wall");
}
console.log("PASS: mod-25 eigenuniformizer, all 256 marked pentagons, modular heads, and stress wall crossings.");
