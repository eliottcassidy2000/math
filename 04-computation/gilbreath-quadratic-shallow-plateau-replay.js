'use strict';
// node gilbreath-quadratic-shallow-plateau-replay.js
const abs=x=>Math.abs(x), mod=(x,p)=>((x%p)+p)%p;
const primes=Array.from({length:97},(_,j)=>j+2).filter(p=>Array.from({length:Math.floor(Math.sqrt(p))-1},(_,j)=>j+2).every(d=>p%d));
const s3=[1,1,0,0],s4=[0,1,0,1,0,0,0,0];
const choose=(c,m,res)=>{let a=15;while(a<=2*c||mod(a,m)!==mod(res,m))a+=15;return a;};
const V=(d,c,i)=>{
 if(d===1)return c*i*(i+1)/2;
 if(d===2)return (choose(c,8,-2*c)*i*i+c*(1-(-1)**i))/8;
 const b=choose(c,d===3?2:1,c),bin=i*(i-1)/2;
 return d===3?b*i+(b*bin+c*(s3[i%4]-1))/2:b*i+b*bin+c*s4[i%8];
};
let checks=0;
for(let d=1;d<=4;d++)for(let c=1;c<=24;c++){
 const a=Array.from({length:200},(_,i)=>V(d,c,i));
 if(a.some((x,i)=>!Number.isInteger(x)||(i&&x<=a[i-1])))throw Error('not increasing integer');
 let g=a.slice(1).map((v,i)=>v-a[i]);for(let j=0;j<d;j++)g=g.slice(1).map((v,i)=>abs(v-g[i]));
 if(g.some(v=>v!==c))throw Error('wrong fold');
 for(const p of primes){const site=Array.from({length:8*p},(_,i)=>mod(2*V(d,c,i),p));
 if(new Set(site).size>=p)throw Error(JSON.stringify({d,c,p}));checks++;}
}
const rows=(S,fn)=>S.map((x,i)=>fn(S[(i+1)%S.length]-x));
const works=S=>{let h=S;for(let j=0;j<3;j++)h=rows(h,x=>x);h=h.map(abs);h=rows(rows(h,abs),abs);return h.every(x=>x===1);};
for(const P of [2,4,8]){const words=[];for(let a=0;a<2**P;a++){
 const s=Array.from({length:P},(_,j)=>(a>>j)&1);if(works(s))words.push(s.join(''));
}if(words.length!==(P===8?16:0))throw Error('wrong phase count');
if(P===8){let canonical='01010000';let orbit=new Set();for(let i=0;i<8;i++){const w=canonical.slice(i)+canonical.slice(0,i);orbit.add(w);orbit.add(w.replace(/[01]/g,x=>x==='0'?'1':'0'));}
if(words.some(w=>!orbit.has(w)))throw Error('wrong orbit');}}
console.log({checks,depth4MarkedPhases:16});
