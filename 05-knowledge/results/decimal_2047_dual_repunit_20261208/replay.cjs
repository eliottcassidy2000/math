
"use strict";
const eq=(a,b)=>{if(JSON.stringify(a)!==JSON.stringify(b))throw Error(JSON.stringify([a,b]));};
const isPrime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
const ord=(b,p)=>{let x=b%p,i=1;while(x!==1){x=x*b%p;i++;}return i;};
const H=(a)=>{const n=a.length,F=(1<<n)-1,D=new Int32Array((F+1)*n);for(let j=0;j<n;j++)D[(1<<j)*n+j]=1;for(let S=1;S<F;S++)for(let t=S;t;t&=t-1){const i=31-Math.clz32(t&-t),v=D[S*n+i];if(v)for(let b=a[i]&~S;b;b&=b-1){const z=b&-b;D[(S|z)*n+31-Math.clz32(z)]+=v;}}return D.slice(F*n).reduce((a,b)=>a+b,0);};
function apex(s,U){let n=s+1;return [...Array.from({length:n},(_,i)=>((1<<n)-(1<<(i+1)))|(!U.includes(i)?1<<n:0)),U.reduce((r,i)=>r|1<<i,0)];}
eq(1024,1000+3*8);eq(2047,2001+2*23);eq(2001,3*23*29);eq(2047,23*89);
eq(88573,23*3851);eq([23,89,3851,47,79].every(isPrime),true);
eq([23,89,3851,47,79].map(p=>[ord(2,p),ord(3,p)]),[[11,11],[11,88],[3850,11],[23,23],[39,78]]);
for(let n=1;n<=20;n++){let x=2**n-1;for(let i=0;i<n;i++){eq(x%2,1);x=(3*x+1)/2;eq(x,3**(i+1)*2**(n-i-1)-1);}eq(x/2,(3**n-1)/2);}
const points=[];
for(let a=1;a<65;a++)for(let b=a+1;b<65;b++)if(a*a+b*b===65*65){let x=a,y=b;while(y){let t=x%y;x=y;y=t;}if(x===1)points.push([a,b]);}
eq(points,[[16,63],[33,56]]);
eq(points.map(([a,b])=>[b-a,b+a]),[[47,79],[23,89]]);
eq(H([14,60,56,48,33,1]),23);eq(H([54,92,120,113,96,66,1]),89);eq(H(apex(12,[0,3,5,6,9,10])),3851);eq(H(apex(11,[0,5,7])),2047);
console.log("PASS: both clocks at 23, the binary-to-ternary Collatz itinerary, both Gaussian pairs and physical tournament cores");
