'use strict';
const ok=(v,m)=>{if(!v)throw Error(m);};
const eq=(a,b,m)=>ok(JSON.stringify(a)===JSON.stringify(b),m);
const B=[[1,1,-1,0],[1,-1,0,-1]];
eq(B.map(u=>B.map(v=>u.reduce((a,x,i)=>a+x*v[i],0))),[[3,0],[0,3]],'signed port Gram');
const M=[[1,0],[0,1],[1,1],[1,-1]], minor=(a,b)=>a[0]*b[1]-a[1]*b[0];
let e=[];for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)e.push(Math.abs(minor(M[i],M[j])));
eq(e,[1,1,1,1,1,2],'port minors');
eq(M.map(w=>w.map(x=>(x+2)%2)),[[1,0],[0,1],[1,1],[1,1]],'bad characteristic fold');
for(let a=-4;a<=4;a++)for(let b=-4;b<=4;b++){
 let c=a+b,d=a-b;
 // U+,U−,V+,V−,G; edge head receives +.
 const v=[0,0,0,0,0];
 for(const [x,y,i] of [[3,0,a],[2,1,-a],[2,0,b],[3,1,-b],
                      [0,4,c],[1,4,-c],[2,4,d],[3,4,-d]]){v[x]-=i;v[y]+=i;}
 eq(v,[0,0,0,0,0],'planar wheel anti-invariant flow');
}
function gcd(a,b){return b?gcd(b,a%b):a<0n?-a:a;}
function F(n,d=1n){n=BigInt(n);d=BigInt(d);let g=gcd(n,d)*(d<0n?-1n:1n);return [n/g,d/g];}
const plus=([a,b],[c,d])=>F(a*d+c*b,b*d);
const neg=([a,b])=>[-a,b];
const sub=(a,b)=>plus(a,neg(b));
const mul=([a,b],[c,d])=>F(a*c,b*d);
const div=([a,b],[c,d])=>F(a*d,b*c);
const same=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const add=x=>x.reduce(plus,F(0));
function dbl(x,y,u,v){
 let A=F(u+v), B=F(u*v);
 const f=xx=>mul(mul(xx,plus(xx,F(u))),plus(xx,F(v)));
 ok(same(mul(y,y),f(x)),'source on curve');
 let m=div(add([mul(F(3),mul(x,x)),mul(F(2),mul(A,x)),B]),mul(F(2),y));
 let X=sub(mul(m,m),plus(A,mul(F(2),x)));
 let Y=sub(mul(m,sub(x,X)),y);
 ok(same(mul(Y,Y),f(X)),'double on curve');
 return [X,Y];
}
for(const [x,y,a,b,X,Y] of [
 [F(72),F(-1332),39,150,F(1,16),F(1225,64)],
 [F(49),F(-4900),51,4851,F(625),F(48100)]
]){
 let U=dbl(x,y,a,b);ok(same(U[0],X)&&same(U[1],Y),'pinned boundary is exactly a double');
}
for(const [m,d] of [[25,24],[169,120],[49,1]]){
 const Q0=[m-d,m,m+d], Q1=[m-d/2,m+d/2,m/2];
 for(const Q of [Q0,Q1])ok(Q.every(a=>a>0)&&new Set(Q.flatMap(a=>[a,-a])).size===6,'distinct packet branch places');
}
ok((2*49-2-8)/4+1===23,'reflection genus');
ok(1+(-2*8+4*4)/2===1,'norm fold genus');
function primeFactors(b){
 let out=[];for(let p=2;p<=b/p;p++)if(b%p===0){out.push(p);while(b%p===0)b/=p;}
 if(b>1)out.push(b);return out;
}
function sf(n){let out=n<0?-1:1;n=Math.abs(n);for(const p of primeFactors(n)){let v=0;while(n%p===0){n/=p;v^=1;}if(v)out*=p;}return out;}
function local(a,b){
 let D=[1];for(const p of primeFactors(b))D.push(...D.map(x=>x*p));D.push(...D.map(x=>-x));
 return D.filter(d=>[49,81,121,256].every(m=>{
   const mod=k=>(k%m+m)%m, Q=new Set(Array.from({length:m},(_,i)=>i*i%m)), z=b/d;
   for(let t=0;t<m;t++){
     let u=t*t%m,w=u*u%m;
     if(Q.has(mod(d*w+a*u+z))||Q.has(mod(d+a*u+z*w)))return true;
   }
   return false;
 })).sort((a,b)=>a-b);
}
const upper=[[1,2,5,10,13,26,65,130,-3,-6,-15,-30,-39,-78,-195,-390],[1],
 [1,21,561,1309,-11,-231,-51,-119],[1,15]].map(L=>L.sort((a,b)=>a-b));
const desc=[
 [189,5850,[[0,0],[-39,0],[-120,540],[-78,468]]],
 [-378,12321,[]],
 [4902,247401,[[0,0],[-51,0],[-3696,124740]]],
 [-9804,23040000,[[240,70560]]]
];
desc.forEach(([a,b,W],i)=>{
 eq(local(a,b),upper[i],'upper descent list');
 let C=new Set([1]);for(const [x,y] of W){
   ok(y*y===x*(x*x+a*x+b),'witness on the descent curve');
   let d=sf(x||b);for(const c of [...C])C.add(sf(c*d));
 }
 eq([...C].sort((a,b)=>a-b),upper[i],'all upper classes are actually realized');
});
let R=dbl(F(1309),F(-104720),51,4851);
ok(same(R[0],F(49))&&same(R[1],F(-4900)),'explicit quarter');
ok(![1,26,-39,-6].includes(sf(72)),'axis half not a double modulo 2-torsion');
ok(![1,561,-51,-11].includes(sf(1309)),'diagonal quarter not a double modulo 2-torsion');
console.log('PASS: nonbinary minors; planar lifted flows; both pinned elliptic doubles; branch counts; four exact descent images.');
