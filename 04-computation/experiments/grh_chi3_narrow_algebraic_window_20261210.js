#!/usr/bin/env node
'use strict';
// Platt/LMFDB certified thousandth intervals, as in the earlier 3.34× replay.
const ordinates=[8039,11249,15704,18261,20455,24059,26577,28218,30745,33897,35608,37551,39485,42616,44120,46274,47514,50375,52496,54193,55642,57584,60026,62206,63176,65294,66623,69513,70819,72656,74005,75622,78217,79637,81611,82470,84412,86327,88652,89646,91335,92753,94394,96874,98126,99533,101374,102116,104765,106246,107970,109137,110523,112154,114217,115898,117369,118299,120255,121278,123890,125010,126397,128052,128937,130811,133032,133990,135820,136826,138095,139998,141647,143638,144251,145919,147224,148603,150716,152318,153190,154815,156136,157148,159718,160568,162415,163417,164674,166066,167867,169598,170847,172307,173060,174971,175930,178256,179518,180431,182192,183086,184431,186467,188004,189001,190601,191630,192710,194664];
const Q=10n**24n;
function floor(a,b){if(b<=0n)throw Error("nonpositive divisor");return a>=0n?a/b:-((-a+b-1n)/b)}
const ceil=(a,b)=>-floor(-a,b);
const I=(a,b=1)=>[floor(BigInt(a)*Q,BigInt(b)),ceil(BigInt(a)*Q,BigInt(b))];
const add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-b,-a],sub=(x,y)=>add(x,neg(y));
const abs=([a,b])=>a>=0n?[a,b]:b<=0n?[-b,-a]:[0n,b>-a?b:-a];
function mul([a,b],[c,d]){const z=[a*c,a*d,b*c,b*d].sort((x,y)=>x<y?-1:x>y?1:0);return [floor(z[0],Q),ceil(z[3],Q)]}
function div(x,[a,b]){return mul(x,[floor(Q*Q,b),ceil(Q*Q,a)])}
function sq(x){const [a,b]=abs(x);return [floor(a*a,Q),ceil(b*b,Q)]}
function isqrt(z){if(z<0n)throw Error("negative square root");if(z<2n)return z;let x=1n<<BigInt(Math.ceil(z.toString(2).length/2));for(;;){let y=(x+z/x)/2n;if(y>=x)return x;x=y}}
function sqrt([a,b]){let l=isqrt(a*Q),h=isqrt(b*Q);return [l,h*h===b*Q?h:h+1n]}
function logSmall(x){const w=div(sub(x,I(1)),add(x,I(1)));if(w[0]<0n||w[1]>=Q/4n)throw Error("atanh domain");
  let t=w,sum=I(0),s=sq(w);for(let j=0;j<22;j++){sum=add(sum,div(t,I(2*j+1)));t=mul(t,s)}let y=mul(I(2),sum);return [y[0],y[1]+1n]}
function cos(x){let d=0;while(abs(x)[1]>Q){x=div(x,I(2));d++} const q=neg(sq(x));let term=I(1),sum=term;
  for(let j=1;j<=18;j++){term=div(mul(term,q),I((2*j-1)*2*j));sum=add(sum,term)}sum=[sum[0]-1n,sum[1]+1n];
  for(let i=0;i<d;i++)sum=sub(mul(I(2),sq(sum)),I(1));return sum}
function expLower(x){let term=I(1),s=term;for(let j=1;j<=28;j++){term=div(mul(term,x),I(j));s=add(s,term)}return s[0]}

function sin(x) {
 let d=0; while(abs(x)[1]>Q){x=div(x,I(2));d++;}
 const nx=neg(sq(x));let t=x,y=x;
 for(let j=1;j<=18;j++){t=div(mul(t,nx),I(2*j*(2*j+1)));y=add(y,t);}
 y=[y[0]-1n,y[1]+1n];
 for(let k=0;k<d;k++){
   y=mul(I(2),mul(y,cos(x)));x=mul(I(2),x);
   y=[y[0]>-Q?y[0]:-Q,y[1]<Q?y[1]:Q];
 }
 return y;
}
const baseLog=mul(I(2000),logSmall(I(1000001,1000000)));
const w=[112,42,200].map(k=>mul(I(k),baseLog)), phi=mul(I(105),baseLog),u=I(19,50);
let head=I(0),C=I(1);
for(const v of w)C=mul(C,mul(div(I(2),v),I(1000001,1000000)));
for(const k of ordinates){
 const y=[I(k,1000)[0],I(k+1,1000)[1]];
 let value=mul(I(2),div(abs(add(cos(mul(y,phi)),u)),add(I(1),u)));
 for(let j=0;j<3;j++){
  const a=div(mul(y,w[j]),I(2));
  const v=div(sqrt(add(sq(sin(a)),j===0?I(0):sq(I(1,2000)))),a);
  value=mul(value,v);
 }
 head=add(head,value);
}
const T=I(195),pi=I(314,100);
const T2=sq(T),T3=mul(T,T2);
const tail=mul(C,add(mul(div(I(3),pi),div(add(I(354,200),I(1,4)),T2)),div(sub(add(mul(I(3),I(528,100)),I(1)),I(2*ordinates.length)),T3)));
if(ordinates.length!==110||add(head,tail)[1]>=I(989,2000)[0])throw Error("zero budget "+[head,tail]);
const le=I(1128,1000);
let term=I(1), exp=I(1);
for(let j=1;j<=24;j++){term=div(mul(term,le),I(j));exp=add(exp,term);}
const rem=div(mul(term,div(le,I(25))),sub(I(1),div(le,I(26))));
if(add(exp,rem)[1]>=I(309,100)[0])throw Error("width bound");
if(expLower(I(354,100))<=div(mul(I(3),T),mul(I(2),mul(pi,I(2718,1000))))[1])throw Error("first log bound");
if(expLower(I(528,100))<=T[1])throw Error("second log bound");

// Coarse analytic constants for the effective cutoff.
if(C[1]>=I(1170)[0])throw Error("Mellin envelope");
if(w[0][0]<=I(22,100)[1]||w[1][0]<=I(8,100)[1]||w[2][0]<=I(39,100)[1])throw Error("box sizes");
if(add(I(14,3000),I(210,27000000000))[1]>=I(467,100000)[0])throw Error("main errors");
console.log(JSON.stringify({scale:'1e-24',headUpper:String(head[1]),tailUpper:String(tail[1]),totalUpper:String(add(head,tail)[1]),widthUpper:String(add(exp,rem)[1])}));
