'use strict';
// Replay with node. Direct rank of retained bidegree columns in the third chart.
const mod=(n,p)=>((n%p)+p)%p;
function bin(n,k,p){if(k<0||k>n)return 0;let a=[1];for(let i=1;i<=n;i++){const b=[1];for(let j=1;j<i;j++)b.push(mod(a[j-1]+a[j],p));b.push(1);a=b;}return a[k];}
function rank(A,p){if(!A.length)return 0;let r=0;for(let j=0;j<A[0].length&&r<A.length;j++){let k=r;while(k<A.length&&!A[k][j])k++;if(k===A.length)continue;[A[r],A[k]]=[A[k],A[r]];let z=1;while(mod(A[r][j]*z,p)!==1)z++;for(let i=r+1;i<A.length;i++){const v=mod(A[i][j]*z,p);for(let l=j;l<A[i].length;l++)A[i][l]=mod(A[i][l]-v*A[r][l],p);}r++;}return r;}
function actual(p,r,s,t,d,f){const J=[];for(let i=0;i<=d;i++)for(let j=0;j<=f;j++)if((i>=r||j>0)&&(d-i>=s||f-j>0))J.push([i,j]);
const A=Array.from({length:Math.min(d+1,t)},(_,k)=>J.map(([i,j])=>mod(bin(i,k,p)*(-1)**(i-k+j),p)));
return J.length-rank(A,p);}
const b=n=>Math.max(0,n+1);
const rect=(d,r,s)=>b(d)-b(d-r)-b(d-s)+b(d-r-s);
function predicted(r,s,t,d,f){let c=0;if(!f)c=b(d)-b(d-t)-b(d-r-s)+b(d-r-s-t);
if(f===1)c=Math.max(0,rect(d,r,s)-rect(d-t,r,s));
return (d+1)*(f+1)-Math.min(r,d+1)-Math.min(s,d+1)-Math.min(t,d+1)+(f===0?rect(d,r,s):0)+c;}
let count=0;
for(const p of [3,5,7,11,13])for(let r=1;r<=(p+1)/2;r++)for(let s=1;s<=(p+1)/2;s++)for(let t=1;t<=(p+1)/2;t++)for(let d=0;d<=2*p;d++)for(let f=0;f<=3;f++){
const a=actual(p,r,s,t,d,f),b=predicted(r,s,t,d,f);
if(a!==b)throw Error(JSON.stringify({p,r,s,t,d,f,a,b}));count++;}
console.log(count+' bidegree checks');
