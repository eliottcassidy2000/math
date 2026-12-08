"use strict";
const q=18480,phi=3840;
const prime=n=>{for(let j=2;j*j<=n;j++)if(n%j===0)return false;return n>1;};
const ds=[];for(let d=q/2-1;ds.length<2;d+=q)if(prime(d))ds.push(d);
const L=n=>{for(let p=2;p*p<=n;p++)if(n%p===0){let a=n;while(a%p===0)a/=p;return a===1?Math.log(p):0;}return Math.log(n);};
function leg(a,d){let b=1,t=(d-1)/2;a%=d;if(!a)return 0;while(t>0){if(t%2)b=b*a%d;a=a*a%d;t=Math.floor(t/2);}return b===1?1:-1;}
function measure(d){const rec=[];for(let n=q+1;n<=2**25;n+=q){const w=L(n)*(1-leg(n,d));if(w)rec.push([n,w]);} const out=[];
 for(let k=18;k<=24;k++){const X=2**k;let C=0,l=0,D=0,count=0;for(const [r,w] of [...rec,[2*X,0]]){if(r<l)continue;const a=Math.max(l,X),b=Math.min(r,2*X);if(a<b)D+=(Math.max(0,b-phi*C)**2-Math.max(0,a-phi*C)**2)/(2*phi);if(r>=2*X)break;if(r>=X)count++;C+=w;l=r;}out.push([k,count,D/X**1.5]);}return out;}
console.log(ds.map(d=>[d,measure(d)]));
