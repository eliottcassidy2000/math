// Outward-rounded fixed-point interval arithmetic on a 10^18 lattice.
const S=10n**18n, I=(l,h=l)=>[l,h], N=n=>I(BigInt(n)*S);
const dec=s=>{let [a,b='']=String(s).split('.');return I(BigInt(a)*S+BigInt((b+'0'.repeat(18)).slice(0,18)));};
const fl=(a,b)=>a/b-(a<0n&&a%b!==0n?1n:0n), ce=(a,b)=>-fl(-a,b);
const plus=(x,y)=>I(x[0]+y[0],x[1]+y[1]), neg=x=>I(-x[1],-x[0]), minus=(x,y)=>plus(x,neg(y));
function mul(x,y){const p=x.flatMap(a=>y.map(b=>a*b));return I(fl(p.reduce((a,b)=>a<b?a:b),S),ce(p.reduce((a,b)=>a>b?a:b),S));}
const div=(x,y)=>{if(y[0]<=0n)throw Error('denominator');return mul(x,I(fl(S*S,y[1]),ce(S*S,y[0])));};
function root(n){if(n<0n)throw Error('radicand');let a=0n,b=S;while(b*b<=n)b*=2n;while(b-a>1n){const m=(a+b)/2n;if(m*m<=n)a=m;else b=m;}return a;}
const sqrt=x=>I(root(S*x[0]),root(S*x[1])+1n);
function log(x){const z=div(minus(x,N(1)),plus(x,N(1))), z2=mul(z,z);let t=z,v=N(0);for(let j=0;j<10;j++){v=plus(v,div(t,N(2*j+1)));t=mul(t,z2);}let sum=mul(N(2),v);
 if(z[1]*100n>15n*S)throw Error('outside Taylor range');
 // remainder <= 2*(.15)^21/[21*(1-.15^2)] < 10^-17.
 return I(sum[0],sum[1]+10n);
}
const pi=I(3141592653589793238n,3141592653589793239n);
function cos(x){
 const turns=Math.round(Number(x[0])/(Number(S)*2*Math.PI));
 x=minus(x,mul(N(2*turns),pi));
 if(x[0]<-3200000000000000000n||x[1]>3200000000000000000n)throw Error('cos range');
 const x2=mul(x,x);let t=N(1),v=t;
 for(let j=1;j<=15;j++){t=neg(div(mul(t,x2),N((2*j)*(2*j-1))));v=plus(v,t);}
 // Taylor through order 31: remainder <= 3.2^32/32! < 10^-17.
 return I(v[0]-10n,v[1]+10n);
}
const gn=[14.13472514,21.02203964,25.01085758,30.42487613,32.93506159,37.58617816,40.91871901,43.32707328,48.00515088,49.77383248,52.97032148,56.44624770,59.34704400,60.83177852,65.11254405,67.07981053,69.54640171,72.06715767,75.70469070,77.14484007,79.33737502,82.91038085,84.73549298,87.42527461];
const G=gn.map(g=>{let v=dec(g.toFixed(8))[0];return I(v-10n**13n,v+10n**13n);});
const weights=G.map(g=>div(N(2),plus(mul(g,g),dec('0.25'))));
const C=dec('0.046192');
let best=null,bestR=null;
for(let u=12500;u<=13333;u++){
 const r=div(N(u),N(10000)),z=sqrt(r),v=log(r),z1=plus(z,N(1));
 let lower=minus(div(mul(N(2),minus(z,N(1))),N(3)),mul(z1,C));
 for(let j=0;j<G.length;j++){
  const dist=sqrt(minus(plus(N(1),r),mul(mul(N(2),z),cos(mul(G[j],v)))));
  const bracket=minus(z1,dist);
  lower=plus(lower,mul(weights[j],I(bracket[0]>0n?bracket[0]:0n,bracket[1]>0n?bracket[1]:0n)));
 }
 if(best===null||lower[0]<best){best=lower[0];bestR=u;}
}
if(best<=574000000000000n)throw Error('inadequate certified margin');
console.log({bestR:bestR/10000,gridMargin:Number(best)/Number(S),continuousMargin:Number(best)/Number(S)-.0003});