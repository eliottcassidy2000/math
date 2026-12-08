'use strict';
const eq=(x,y,m)=>{if(JSON.stringify(x)!==JSON.stringify(y))throw Error(m+': '+JSON.stringify([x,y]));};
function dp(u){
 const n=u.length+1,F=(1<<n)-1,A=Array(n).fill(0),d=new Float64Array((F+1)*n),h=new Float64Array(F+1);h[0]=1;
 for(let i=0;i<n-1;i++){for(let j=i+1;j<n-1;j++)A[i]|=1<<j;if(u[i]==='A')A[n-1]|=1<<i;else A[i]|=1<<(n-1);}
 for(let i=0;i<n;i++)d[(1<<i)*n+i]=1;
 for(let S=1;S<=F;S++)for(let i=0;i<n;i++){
   const x=d[S*n+i];h[S]+=x;if(x)for(let j=0;j<n;j++)if((A[i]>>j&1)&&!(S>>j&1))d[(S|1<<j)*n+j]+=x;
 }
 return [h[F],h.reduce((s,x,i)=>s+x*h[F^i],0)];
}
const B='ABBABAABBBB',A='ABAABBBAABB';
eq(dp(B),[1141,160624],'first board');eq(dp(A),[1147,160624],'second board');
const choose=(n,k)=>k>n?0:k===0?1:n*choose(n-1,k-1)/k;
function coeff(w){let f=[1,0,0,0,0,0];for(let i=0;i<w.length;i++)if(w[i]==='A')for(let j=i+1;j<w.length;j++)if(w[j]==='B')
 for(let r=0;2*r<=j-i-1;r++)f[r+1]+=2*choose(j-i-1,2*r);return f;}
const a=coeff(A),b=coeff(B);eq(a.map((x,i)=>x-b[i]),[0,0,-2,8,0,0],'packing polynomial');
for(const w of [A,B,'AB','ABBA','ABBBBAAB','AAABBB']){
 const n=w.length,z=[...w].map(x=>x==='B'?1:-1),r=z.slice().reverse(),p=z.map((x,i)=>(x+r[i])/2),q=z.map((x,i)=>(x-r[i])/2);
 for(const t of [0,.5,1,1.5,2,3]){
 let C=0,cc=0,cross=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){
  const k=t**(j-i-1);if(w[i]==='A'&&w[j]==='B')C+=k;
  cc+=k*(1+q[j]-q[i]-p[i]*p[j]-q[i]*q[j])/4;
  cross+=k*(p[i]*q[j]+q[i]*p[j]);
 }
 eq(cross,0,'orthogonal components');eq(C,cc,'weighted split');
 }
}
console.log('Exact12-vertex profile, packing coefficient difference, and orthogonal splitting pass.');
