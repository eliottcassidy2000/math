const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a), mod=(a,b)=>((a%b)+b)%b;
function inv(a,b){let s=0,t=1,x=b,y=mod(a,b);while(y){const q=Math.floor(x/y);[x,y]=[y,x-q*y];[s,t]=[t,s-q*t];}if(x!==1)throw Error("inverse");return mod(s,b);}
function meet(A,B){
 const [a,b,m,r=a]=A,[c,d,n,s=c]=B,L=Math.max(a,c),H=Math.min(b,d),g=gcd(m,n);
 if(L>H||(s-r)%g)return null;
 const w=n/g,shift=w===1?0:mod((s-r)/g*inv(m/g,w),w);
 const M=m*w,T=mod(r+m*shift,M),u=L+mod(T-L,M),v=H-mod(H-T,M);
 return u>v?null:[u,v,M];
}
const move=([l,h,m],a)=>[l+a,h+a,m];
function arms(T,y,P){
 const [l,h,d]=T;
 return [meet([Math.max(0,l-y),h-y,d,l-y],P),meet([Math.max(0,y-h),y-l,d,y-l],P)].filter(Boolean);
}
function list([a,b,d]){let z=[];for(let i=a;i<=b;i+=d)z.push(i);return z;}
function on(x,S){return x>=S[0]&&x<=S[1]&&(x-S[0])%S[2]===0;}
function check([A,B,C,P,Q,R]){
 const Y=list(B).map(y=>[arms(A,y,P),arms(C,y,Q)]),actual=new Set();
 for(const y of list(B))for(const x of list(A))for(const z of list(C)){
   const a=Math.abs(x-y),b=Math.abs(y-z),c=Math.abs(a-b);if(on(a,P)&&on(b,Q)&&on(c,R))actual.add(c);
 }
 let n=0;for(const t of list(R)){const y=Y.some(([p,q])=>p.some(a=>q.some(b=>meet(a,move(b,t))||meet(a,move(b,-t)))));if(y!==actual.has(t))throw Error([A,B,C,P,Q,R,t]);n++;}
 return n;
}
function prime(N){
 const a=new Uint8Array(N+1);a.fill(1,2);for(let i=2;i*i<=N;i++)if(a[i])for(let j=i*i;j<=N;j+=i)a[j]=0;
 let p=[];for(let i=3;i<=N;i++)if(a[i])p.push(i);return p.slice(1).map((x,i)=>(x-p[i])/2);
}
function rows(z,t){
 const out=[];for(let i=0;i+t<z.length;i++){
   let g=0,L=z[i],H=z[i],X=0;
   for(let j=0;j<=t;j++){const x=z[i+j];g=gcd(g,x-z[i]);L=Math.min(L,x);H=Math.max(H,x);if((j&t)===j)X^=x;}
   if(!g){out.push([0,0,1]);continue;}
   const u=(X>>(31-Math.clz32(g&-g)))&1,cap=(H-L)/g;
   out.push([u*g,(cap-((cap-u)&1))*g,2*g]);
 }return out;
}
function test(){
 let cells=0,checks=0,st=919;
 const rnd=(n)=>{st=(Math.imul(1664525,st)+1013904223)>>>0;return (st>>>9)%n;};
 const sample=()=>{const a=rnd(14),d=1+rnd(7),b=a+d*rnd(7);return [a,b,d];};
 for(let i=0;i<10000;i++){checks+=check(Array.from({length:6},sample));cells++;}
 const z=prime(30000);
 for(let t=3;t<=24;t++){
  const c=rows(z,t),p=rows(z,t-1),a=rows(z,t-2);
  for(let i=0;i<c.length;i++){checks+=check([a[i],a[i+1],a[i+2],p[i],p[i+1],c[i]]);cells++;}
 }
 return {cells,checks};
}
console.log(test());
