'use strict';
const A=require('node:assert/strict');
let rows=[[0,0,0]], D=1, count26=0, stats;
for(let l=1;l<=26;l++) {
 const next=[];
 const pow=2**(l-1);
 for(const [N,C,w] of rows)for(let b=0;b<=1;b++){
   const n=D*b+2*N;
   if(2*n<3*D)next.push([n,b*D+2*C,b*pow+w]);
 }
 rows=next;D*=3;
 if(l===24){
   let c=0,p=0;
   for(const [,,w] of rows){
     if(w>>>21===4)c++;
     if(w>>>20===9)p++;
   }
   stats=[c,p];A(c===7736&&p===2579);
 }
 if(l===26){count26=rows.length;A(count26===58750);}
}
function passes(e,L) {
 let U=3n**BigInt(e-1)*((1n<<BigInt(e))-3n), words=[];
 for(let i=0;i<L;i++){const b=U&1n;words.push(b);U=(3n*U+b)/2n;}
 let n=0n,d=1n;for(let i=L-1;i>=0;i--){n=words[i]*d+2n*n;d*=3n;if(2n*n>=d)return false;}
 return true;
}
for(let e=3;e<=24;e++)A(!passes(e,21));
function powmod(a,x,mod){let y=1n;while(x){if(x&1n)y=y*a%mod;a=a*a%mod;x>>=1n;}return y;}
let e=1n;
for(let l=4;l<=50;l++){
 const m=1n<<BigInt(l),step=1n<<BigInt(l-3);
 if(19n*powmod(3n,e,m)%m!==9n)e+=step;
 A(19n*powmod(3n,e,m)%m===9n&&e%4n===1n);
}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
for(let a=2;a<=8;a++)for(let b=1;b<a;b++)if(gcd(a,b)===1&&(a+b)%2===1){
 const D=a+b;
 for(let k=1;k<=4;k++){
  const v=Array.from({length:k+1},(_,i)=>b**(k-i)*a**i);
  // epsilon=1/(4Da), rational inequalities use one common grid per endpoint.
  const t=Array.from({length:D},(_,i)=>i).find(i=>v[0]*i%D===(D-1)/2);
  const r=v.map(x=>x*t%D);A(r.every((x,i)=>x===(D+(i%2?1:-1))/2));
  const pos=Math.max(...v.filter((_,i)=>i%2)),neg=Math.max(...v.filter((_,i)=>!(i%2)));
  for(const [s,w] of [[1,pos],[-1,neg]]) {
    const Q=4*D*a*w;
    const T=t*(Q/D)+s;
    A(v.every(x=>{const z=x*T%Q;return Math.abs(2*z-Q)<=Q/D+2*w;}));
    A(v.some(x=>{const z=x*(T+s)%Q;return Math.abs(2*z-Q)>Q/D+2*w;}));
  }
 }
}
console.log({depth24:stats,viable26:count26,exponentsExcluded:[3,24],periodicChannelBits:50});
