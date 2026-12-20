const n=16384, S=200000, z=new Uint8Array(S),P=[];for(let x=2;P.length<n+2&&x<S;x++)if(!z[x]){P.push(x);for(let j=x*x;j<S;j+=x)z[j]=1;}if(P.length!==n+2)throw Error("sieve");
const h=P.slice(2).map((p,i)=>(p-P[i+1])/2);
let v=Int32Array.from(h,a=>a<3?a:3+4*Math.floor((a-3)/4)+((a-3)&1)+2), prev=new Int32Array(n), u=new Int32Array(n), p=Int32Array.from(h,(a,i)=>a<3?a:v[i]-2), old=new Int32Array(n), m=new Int32Array(n);
let first=-1, count=0, marks=h.filter(x=>x>=3).length;
for(let s=0;s<n;s++){
 if(v[0]<=1)count++;else if(first<0)first=s;
 for(let i=0;i+1<n-s;i++){
   let w=Math.max(v[i]-p[i+1],v[i+1]-p[i]);
   if(s)w=Math.min(w,Math.max(prev[i]-old[i+2],prev[i+2]-old[i]));
   u[i]=w;m[i]=Math.max((p[i]^p[i+1])&1,p[i]-v[i+1],p[i+1]-v[i]);
 }
 [prev,v,u]=[v,u,prev];[old,p,m]=[p,m,old];
}
if(count!==n||first!==-1||marks!==12443)throw Error(JSON.stringify({n,count,first,marks})); console.log({n,count,first,marks});
