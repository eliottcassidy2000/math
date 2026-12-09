"use strict";
// node check.js from any directory. Inherits the four quaternion graphs,
// class-number and Euler-product estimates; recomputes the new total masses
// and their directed interval comparison, plus the exact 5/6/7 finite lift.
const fs=require("node:fs"),path=require("node:path"),assert=require("node:assert/strict");
const file=path.join(__dirname,"../pollock_five_adic_scale_branch_20261203/graph.js");
const source=fs.readFileSync(file,"utf8").split("const cases=")[0];
const marker="out.push({s,mn,mx,h,scale,gamma:";
assert(source.includes(marker));
const run=new Function(source.replace(marker,
 "let W=0n; for(let j=0;j<orb.length;j++) W+=BigInt(next[orb[j]]); out.push({s,mn,mx,h,W,scale,gamma:")+"\nreturn run;")();

const S=10n**16n, D=2n**49n;
function ceil(a,b){return a>=0n?(a+b-1n)/b:a/b;}
function floor(a,b){return -ceil(-a,b);}
const hi=(a,b)=>ceil(a*S,b),lo=(a,b)=>floor(a*S,b);
function close(a,b){
 const x=lo(a-b,a+b),y=hi(a-b,a+b); let l=x,h=y,L=0n,H=0n;
 for(let i=1n;i<=39n;i+=2n){
  L+=2n*l/i; H+=ceil(2n*h,i);
  l=l*x*x/(S*S); h=ceil(h*y*y,S*S);
 }
 // Tail on [1,2] < 2/(3^41*41*(1-1/9)) < 1/S.
 assert(18n*S<8n*41n*3n**41n);
 return [L,H+1n];
}
const [l2,h2]=close(2n,1n);
function log(a,b=1n){
 if(a<b){const [l,h]=log(b,a);return [-h,-l];}
 let j=0n; while(a>=2n*b){b*=2n;j++;}
 const [l,h]=close(a,b); return [l+j*l2,h+j*h2];
}
const H=(a,b)=>log(a,b)[1],L=(a,b)=>log(a,b)[0];

const cases=[
 ["29,33,49",[[3,3],[7,49],[11,11],[29,29]],[[5,76,104,174],[17,82,98,174]],562275976961159n,241342687714256864256n,7443n,624500n,16n],
 ["33,37,41",[[3,3],[11,11],[37,37],[41,41]],[[29,70,132,164],[53,82,132,152]],562242945414665n,227914892973020779776n,7808n,593600n,16n],
 ["19,23,31",[[19,19],[23,23],[31,31]],[[9,29,60,95]],561305660849314n,38592739836160053600n,18174n,348500n,26n],
 ["19,23,27",[[3,27],[19,19],[23,23]],[[19,34,61,81]],561471198144853n,44738015310835044384n,16342n,352200n,26n],
];
assert(5n**3n*3n**16n>4n**16n); // geometric-level ratio <3/4
for (const [name,mods,reps,q,W,g,h,e] of cases){
 const got=run(100,mods,reps).out.at(-1); assert.equal(BigInt(got.h),q); assert.equal(got.W,W);
 const Cn=84n*e,Cd=198n*10n**7n;
 const E=10n**7n,t=24000n;
 assert(H(q,D)+ceil(g*H(5n),E)<0);
 const r=hi((E-g)*(t+2n)-E*t+e*(2n*t),E*(2n*t));
 const eta=lo(E*2000000n-t*e*2000000n-t*E,t*E*2000000n);
 const psi=lo((17n*5000n-293n*256n)*E-e*5000n*256n,256n*5000n*E)+lo(3n,16n*t);
 assert(r<0n && eta*(h+12510n)>10n*S && psi*(h+12n)>6n*S && h>3n*t);
 const b=H(W*Cd,D*Cn)+ceil(99n*g*H(5n),E)+r*h,A=H(96n*Cd,Cn);
 const terms=[
 H(2n)+b,
 b+A+hi(6873n,100n)-L(40320n)+H(836n*61n*79n,100000n*100n*1000n)+10n*H(h+12510n)-eta*h,
 b+A+hi(7118n,100n)-2n*L(24n)+H(63n,1000n)+2n*H(6084n,10000n)+9n*H(h+12510n)-eta*h,
 b+A+2901n*S+H(8n)+6n*H(h+12n)-psi*h
 ];
 let s=0n;
 for(const x of terms){
  assert(x<0n);let term=S,sum=S;
  for(let j=1n;j<=8n;j++){term=floor(term*(-x),j*S);sum+=term;}
  s+=ceil(S*S,sum);
 }
 assert(s<S);
 console.log(name,"norm log cutoff",String(h),"target log cutoff",String(3n*h/2n+20n),
  "log ceilings (millis)",terms.map(x=>String(ceil(1000n*x,S))),"sum ceiling (millionths)",String(ceil(1000000n*s,S)));
}

const oct=x=>(2n*x**3n+x)/3n;
let endpoint=2030719999999n;
for(const [C,w] of [[65285683n,1007635n],[11579n,583975847n],[309n,8147637560840n]]){
 const gap=x=>2n*x*(x-1n)+1n;
 assert(gap(w)<=endpoint-C && endpoint-C<gap(w+1n));
 endpoint+=oct(w);console.log("inclusive endpoint",String(endpoint));
}
assert.equal(endpoint,360581836066702056247793268876687146305n);
