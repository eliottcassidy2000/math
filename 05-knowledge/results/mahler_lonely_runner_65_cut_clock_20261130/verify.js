'use strict';
const A=require("node:assert/strict");
function gcd(a,b) { return b===0n?(a<0n?-a:a):gcd(b,a%b); }
function f(a,b=1) {
 let n=BigInt(a),d=BigInt(b);if(d<0n){n=-n;d=-d;}
 const k=gcd(n,d);return [n/k,d/k];
}
const add=([a,b],[c,d])=>f(a*d+b*c,b*d);
const neg=([a,b])=>[-a,b];
const sub=(a,b)=>add(a,neg(b));
const mul=([a,b],[c,d])=>f(a*c,b*d);
const div=(a,[c,d])=>mul(a,f(d,c));
const cmp=([a,b],[c,d])=>a*d-b*c;
const ok=(a,b)=>A(cmp(a,b)<=0n);
const eq=(a,b)=>A(cmp(a,b)===0n);
function pow(x,n){let y=f(1);for(let i=0;i<n;i++)y=mul(y,x);return y;}
const L=f(3,2), d0=f(16,195),ys=f(8,65),half=f(1,2), dStar=f(11,130);
const F=(k,y)=>sub(mul(pow(L,k+1),y),half);
const upper=sub(half,d0),lowUpper=sub(f(1,4),mul(L,d0));
A(cmp(mul(pow(L,2),lowUpper),div(add(f(1),mul(f(2),d0)),f(3)))<0n);
A(cmp(mul(pow(L,5),d0),upper)>0n);
eq(F(3,ys),ys);eq(F(4,d0),ys);
A(cmp(mul(pow(L,4),ys),half)>0n);
eq(mul(pow(L,4),d0),f(27,65));
eq(sub(half,mul(pow(L,3),ys)),dStar);
const C=pow(L,4),B=pow(L,5);
function Y(l){return add(d0,div(sub(d0,ys),sub(mul(pow(C,l),B),f(1))));}
function ret(l,y){let w=F(4,y);for(let i=0;i<l;i++)w=F(3,w);return w;}
function inv(l,y){return add(Y(l),div(sub(y,Y(l)),mul(pow(C,l),B)));}
for(let l=1;l<=9;l++){
 const a=Y(l),b=Y(l+1);
 A(cmp(a,b)<0n);A(cmp(b,d0)<0n);eq(ret(l,a),a);eq(ret(l+1,b),b);
 A(cmp(inv(l,b),inv(l+1,a))<0n);
 // Replay mixed return words on the true local map. Terminal value is inside J.
 const word=[l,l+1,l,l,l+1,l+1,l];
 const x0=word.reduceRight((x,s)=>inv(s,x),a);let y=x0;
 for(const s of word){
   let x=y;
   for(const zeros of [4,...Array(s).fill(3)]){
     for(let k=0;k<zeros;k++){
       ok(a,x);A(cmp(x,f(1,3))<0n);x=mul(L,x);
     }
     A(cmp(x,f(1,3))>0n);ok(x,f(27,65));
     x=sub(mul(L,x),half);ok(a,x);ok(x,ys);
   }
   y=x;
 }
 eq(y,a);
}
const phase=[8n,12n,18n,27n], coeff=[8n,33n,63n];
for(let K=0;K<=25;K++){
 const den=16n**BigInt(K), j=coeff[K%3], number=den*j;
 A(j>0n&&j<65n);A(number%65n===8n);
 const m=(number-8n)/65n;A(m>=0n&&m<den);
 let p=number,q=65n;
 for(let i=0;i<=4*K;i++){
   A(65n*(p%q)===q*phase[i%4]);
   p*=3n;q*=2n;
 }
}
for(let m=1;m<=20;m++){
 const mult=2n**BigInt(m);
 for(let k=0;k<5;k++){
   const phase0=mult*BigInt(k)%5n;
   if(phase0!==2n&&phase0!==3n)continue;
   for(let i=0;i<=m;i++){
    const speed=2n**BigInt(m-i)*3n**BigInt(i);
    A(speed*BigInt(k)%5n===(i%2?5n-phase0:phase0));
   }
 }
}
// Exhaustively compare with the structural independence proof at 16,32 sites.
for(const M of [4,8]){
 const size=4*M, adj=Array(size).fill(0n);let best=0;
 const S=[...Array.from({length:M-1},(_,u)=>M+u+1),2*M,3*M];
 for(let i=0;i<size;i++)for(const s of S)adj[i]|=1n<<BigInt(i^s);
 function visit(v,U,count){
   if(v===size){best=Math.max(best,count);return;}
   visit(v+1,U,count);
   if(!(adj[v]&U))visit(v+1,U|(1n<<BigInt(v)),count+1);
 }
 visit(0,0n,0);A(best===M+1);
}
console.log({firstLocalMargin:"11/130",nonperiodicSupremum:"16/195",sourceClockCoefficients:coeff.map(Number),independence32:9});
