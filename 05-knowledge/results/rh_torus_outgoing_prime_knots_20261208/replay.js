// Outward-rounded fixed-point interval arithmetic on a 10^18 lattice.
const S=10n**18n, I=(l,h=l)=>[l,h], N=n=>I(BigInt(n)*S);
const dec=s=>{let [a,b='']=String(s).split('.');return I(BigInt(a)*S+BigInt((b+'0'.repeat(18)).slice(0,18)));};
const fl=(a,b)=>a/b-(a<0n&&a%b!==0n?1n:0n), ce=(a,b)=>-fl(-a,b);
const plus=(x,y)=>I(x[0]+y[0],x[1]+y[1]), neg=x=>I(-x[1],-x[0]), minus=(x,y)=>plus(x,neg(y));
function mul(x,y){const p=x.flatMap(a=>y.map(b=>a*b));return I(fl(p.reduce((a,b)=>a<b?a:b),S),ce(p.reduce((a,b)=>a>b?a:b),S));}
const div=(x,y)=>{if(y[0]<=0n)throw Error('denominator');return mul(x,I(fl(S*S,y[1]),ce(S*S,y[0])));};
function root(n){if(n<0n)throw Error('radicand');let a=0n,b=S;while(b*b<=n)b*=2n;while(b-a>1n){const m=(a+b)/2n;if(m*m<=n)a=m;else b=m;}return a;}
const sqrt=x=>I(root(S*x[0]),root(S*x[1])+1n);
function log(x){const z=div(minus(x,N(1)),plus(x,N(1))), z2=mul(z,z);let t=z,v=N(0);for(let j=0;j<25;j++){v=plus(v,div(t,N(2*j+1)));t=mul(t,z2);}let sum=mul(N(2),v);
 if(z[1]*100n>34n*S)throw Error('outside Taylor range');
 // remainder <= 2*(.34)^51/[51*(1-.34^2)] < 10^-17.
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

const gamma=[I(dec('14.13472')[0],dec('14.13474')[0]),I(dec('21.02203')[0],dec('21.02205')[0])];
const absI=x=>I(x[0]<=0n&&x[1]>=0n?0n:[-x[1],x[0]].reduce((a,b)=>a>b?a:b),[-x[0],x[1]].reduce((a,b)=>a>b?a:b));
const log2=log(N(2)),log5half=plus(log2,div(log(dec('1.25')),N(2)));
for(let i=0;i<2;i++){
 const a=mul(absI(cos(mul(gamma[i],log2))),absI(cos(mul(gamma[i],log5half))));
 if(a[1]>dec(i?'0.15':'0.35')[0])throw Error('clock bound');
 console.log('Filter bound:',i+1,Number(a[1])/Number(S));
}
let C=dec('0.046192');
for(let i=0;i<2;i++){
 const g=dec(i?'21.023':'14.135');
 const term=div(mul(N(2),dec(i?'0.85':'0.65')),plus(mul(g,g),dec('0.25')));
 C=minus(C,term);
}
const z=sqrt(dec('1.25'));
const scaled=mul(z,minus(div(mul(N(2),minus(z,N(1))),N(3)),mul(plus(z,N(1)),C)));
if(scaled[0]<=3000000000000000n)throw Error('sign margin');
console.log('Certified normalized margin >',Number(scaled[0])/Number(S));
