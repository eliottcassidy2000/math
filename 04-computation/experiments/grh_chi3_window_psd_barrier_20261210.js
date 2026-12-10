#!/usr/bin/env node
'use strict';
// Platt/LMFDB intervals, encoded by integers in units of 1/1000.
const ordinates=[8039,11249,15704,18261,20455,24059,26577,28218,30745,33897,35608,37551,39485,42616,44120,46274,47514,50375,52496,54193,55642,57584,60026,62206,63176,65294,66623,69513,70819,72656,74005,75622,78217,79637,81611,82470,84412,86327,88652,89646,91335,92753,94394,96874,98126,99533,101374,102116,104765,106246,107970,109137,110523,112154,114217,115898,117369,118299,120255,121278,123890,125010,126397,128052,128937,130811,133032,133990,135820,136826,138095,139998,141647,143638,144251,145919,147224,148603,150716,152318,153190,154815,156136,157148,159718,160568,162415,163417,164674,166066,167867,169598,170847,172307,173060,174971,175930,178256,179518,180431,182192,183086,184431,186467,188004,189001,190601,191630,192710,194664];
const ix=[0,1,4], lens=[10,7,1];
if(ordinates.length!==110||ix.map(i=>ordinates[i]).join(',')!=='8039,11249,20455')throw Error("zero list");
let count=0;
for(let i=-10;i<=10;i++)for(let j=-7;j<=7;j++)for(let k=-1;k<=1;k++){
 const d=[i,j,k];
 if(d.reduce((a,v)=>a+Math.abs(v),0)<=1)continue;
 const lo=d.reduce((a,v,h)=>a+v*ordinates[ix[h]]+Math.min(v,0),0);
 const hi=d.reduce((a,v,h)=>a+v*ordinates[ix[h]]+Math.max(v,0),0);
 if(lo<=-195000||hi>=195000||(lo<=0&&hi>=0))throw Error("range or zero");
 for(const n of ordinates)
   if(lo<=n+1&&hi>=n||lo<=-n&&hi>=-n-1)throw Error("spectral coincidence");
 count++;
}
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


const r=div(add(logSmall(I(6,5)),logSmall(I(361,240))),I(2));
const a=[I(9659,10000),I(-8184,10000),I(145,1000)];
const firstWeight=div(add(sqrt(I(6)),sqrt(I(2))),I(4));
const secondWeight=sub(I(1),div(sq(I(22,63)),I(2)));
if(a[0][1]>=firstWeight[0]||abs(a[1])[1]>=secondWeight[0]||a[2][1]>=I(1,2)[0])
  throw Error("path weights");
const gamma=ix.map(i=>[I(ordinates[i],1000)[0],I(ordinates[i]+1,1000)[1]]);
// On 8192 cells, compare the midpoint and subtract a rigorous common
// Lipschitz budget; r[1] covers the entire required symmetric interval.
const N=8192, rUp=[r[1],r[1]];
const lip=gamma.reduce((z,f,i)=>add(z,mul(f,abs(a[i]))),I(0));
const slack=div(mul(lip,rUp),I(2*N))[1];let lo=Q;
for(let j=0;j<N;j++){
 const t=mul(rUp,I(2*j+1,2*N));
 const v=gamma.reduce((z,f,i)=>add(z,mul(a[i],cos(mul(f,t)))),I(0));
 if(v[0]-slack<lo)lo=v[0]-slack;
}
if(lo<=I(1,4)[1])throw Error("dual margin "+lo);
console.log(JSON.stringify({count,lens,cells:N,scale:'1e-24',dualLower:String(lo)}));
