
"use strict";
function check(a,msg){if(!a)throw Error(msg);}
function read(path,kind,K,N,E,C){
 const raw=require('fs').readFileSync(path,'utf8').trim().split(/\r?\n/);
 const heads=raw.filter(s=>s[0]===kind), tail=heads.at(-1);
 check(tail===kind+' '+N+' '+K+' '+E+' '+C,'unmatched summary');
 const miss=raw.filter(s=>/^\d+$/.test(s)).map(Number);
 check(miss.length===E&&miss.at(-1)===C&&miss.every((x,i)=>x>0&&(!i||x>miss[i-1])),'malformed exceptional set');
 return miss;
}
function tiny(f,E,j,last){
 const L=E.at(-1), mask=(1n<<BigInt(L+1))-1n;
 let A=1n;const D=[];for(let n=1n;f(n)<=L;n++)D.push(f(n));
 for(let i=0;i<j;i++){const B=A;for(let d of D)A|=B<<d;A&=mask;}
 const R=E.filter(x=>!(A>>BigInt(x)&1n));
 check((R.at(-1)||0)===last,'small hole bound');return R;
}

const T=x=>x*(x+1n)*(x+2n)/6n,O=x=>x*(2n*x*x+1n)/3n;
function bin(f,X){let a=0n,b=1n;while(f(b)<=X)b*=2n;while(b-a>1n){let c=(a+b)/2n;if(f(c)<=X)a=c;else b=c;}return a;}
function lift(f,L,C){
 const a0=bin(f,L+1n),g0=f(a0)-f(a0-1n);
 if(g0<=C)throw Error("lower fallback gap");
 let low=a0,high=2n*a0+2n;
 function ok(a){return f(a+1n)-f(a)-1n<=L&&f(a)-f(a-1n)+C<=L;}
 while(ok(high))high*=2n;
 while(high-low>1n){const m=(high+low)/2n;if(ok(m))low=m;else high=m;}
 if(!ok(low))throw Error("upper fallback gap");
 return {L:L.toString(),Ecap:String(C),a0:String(a0),A:String(low),U:String(f(low+1n)-1n),g0:String(g0)};
}
const t=lift(T,10n**9n,343867n),o6=lift(O,10n**9n,11579n),o7=lift(O,BigInt(o6.U),309n);
const x=[19,15,11,2,3,9,11], y=x.map(z=>BigInt(z)-10n);
const q=y.reduce((a,b)=>a+b*b,0n)/2n;
const test=x.map(a=>String(O(BigInt(a))));

const tet=read(process.argv[2],'t',4,1000000000,241,343867);
const oct=read(process.argv[3],'o',5,1000000000,180,11579);
check(tiny(T,tet,5,0).length===0,'tetrahedral');
check(tiny(O,oct,6,309).join()==='17,35,55,61,73,79,80,200,206,213,225,309','octahedral six');
check(tiny(O,oct,7,0).length===0,'octahedral seven');
check(t.U==='14900761196859'&&o7.U==='4796639237271682143','endpoint');
check(q===111n&&test.reduce((a,b)=>a+BigInt(b),0n)===9130n,'nonlinear example');
let p=1n,z=1n;
for(let k=1;k<=50;k++){
 const x=[2n*z,p-z,p-z,-p,-p], e=(-1n)**BigInt(k);
 check(x.reduce((a,b)=>a+b,0n)===0n&&x.reduce((a,b)=>a+b**2n,0n)===2n*(5n*z*z+2n*e)&&x.reduce((a,b)=>a+b**3n,0n)===-6n*z*e,'golden check');
 [p,z]=[p+z,p];
}
console.log(JSON.stringify({t,o6,o7,octahedralExample:9130},null,2));
