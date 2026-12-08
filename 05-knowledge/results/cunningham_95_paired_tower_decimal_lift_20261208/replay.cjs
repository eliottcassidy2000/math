
"use strict";
const eq=(x,y)=>{if(JSON.stringify(x)!==JSON.stringify(y))throw Error(JSON.stringify([x,y]));};
function board(t){const A=[6,12,8,1];return Array.from({length:t+3},(_,i)=>{
 let a=0,u=i>=3?0:i+1;for(let j=0;j<t+3;j++){let v=j>=3?0:j+1;if(u===v?i<j:A[u]>>v&1)a|=1<<j;}return a;
});}
function paths(A){const P=[];function go(w,s){if(w.length===A.length){P.push(w.join(""));return;}for(let i=0;i<A.length;i++)if(!(s>>i&1)&&(!w.length||(A[w.at(-1)]>>i&1)))go([...w,i],s|1<<i);}go([],0);return P;}
function h(A){let n=A.length,F=(1<<n)-1,D=new Int32Array((F+1)*n),total=0;for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;for(let s=1;s<F;s++)for(let x=s;x;x&=x-1){let i=31-Math.clz32(x&-x),v=D[s*n+i];if(v)for(let y=A[i]&~s;y;y&=y-1){let z=y&-y;D[(s|z)*n+31-Math.clz32(z)]+=v;}}for(let j=0;j<n;j++)total+=D[F*n+j];return total;}
for(let t=1;t<=9;t++){
 let a=board(t),b=a.slice(),y=t+2;
 b[1]^=1<<y;b[y]^=2;
 eq([h(a),h(b)],[3*2**t-1,t===1?5:3*2**t+1]);
 if(t>=2&&t<=6){const l=paths(a),r=new Set(paths(b)),c=l.filter(x=>r.has(x)).length;eq([l.length-c,r.size-c,c],[2**t-1,2**t+1,2**(t+1)]);}
}
function pow(a,n,m){let v=1;a=(a%m+m)%m;for(;n;n=Math.floor(n/2),a=a*a%m)if(n%2)v=v*a%m;return v;}
function ord(a,m){a=(a%m+m)%m;let v=a,k=1;while(v!==1){v=v*a%m;k++;}return k;}
eq([23,47,95,191,383].map(q=>[ord(2,q),ord(3,q)]),[[11,11],[23,23],[36,36],[95,95],[191,191]]);
eq([pow(2,31,95),ord(3*48,95),pow(2,47,95),pow(3,47,95)],[3,6,53,67]);
for(let j=0;j<300;j++)eq((12*pow(2,j,95)-1)%95===0,j%36===3);
for(let k=2;k<=5;k++){eq(ord(-11,10**k),2**Math.max(1,k-2)*5**(k-1));eq(ord(89,10**k),2**Math.max(1,k-3)*5**(k-1));}
let a=11,b=87,c=89;
for(let j=0;j<15;j++){eq((a+b+2)%100,0);eq(c-b,2**(j+1));a=2*a+1;b=2*b+1;c=2*c+1;}
console.log("PASS: simultaneous physical rails, exact mark exchange, resumed clocks and decimal lift");
