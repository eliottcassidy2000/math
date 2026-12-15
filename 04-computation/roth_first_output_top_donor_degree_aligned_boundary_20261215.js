
let seed=92851;
const rnd=n=>(seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n;
const M=(x,p)=>((x%p)+p)%p;
function cutoff(p,d,s,e,A,B,k,b){
 const m=p*(d-1),L=m+e-A-B,D=k*d;
 function inv(i){let w=1;while(w*i%p!==1)w++;return w;}
 let f=Array(D+1).fill(0);f[0]=1;
 for(let j=1;j<=k;j++)for(let i=j*d;i>=0;i--)f[i]=M(b*f[i]+(i>=d?f[i-d]:0),p);
 const V=[Array(D).fill(0)];V[0][0]=1;
 for(let i=1;i<=m+e;i++){const a=V.at(-1),v=[0,...a.slice(0,-1)],x=a[D-1];for(let j=0;j<D;j++)v[j]=M(v[j]-x*f[j],p);V.push(v);}
 const S=[];for(const a of V.slice(A,A+L+1)){
  let v=[...a];for(const [i,u] of S){const x=v[i];for(let j=i;j<D;j++)v[j]=M(v[j]-x*u[j],p);}
  const i=v.findIndex(x=>x);if(i>=0){const x=inv(v[i]);S.push([i,v.map(y=>M(x*y,p))]);}
 }
 const reduce=a=>{let v=[...a];for(const [i,u] of S){const x=v[i];for(let j=i;j<D;j++)v[j]=M(v[j]-x*u[j],p);}return v;};
 const U=Array.from({length:e+1},(_,i)=>reduce(V[m+i])),W=Array.from({length:e+1},(_,i)=>reduce(V[i].map(x=>M(b*x,p))));
 const C=[];for(let q=0;q<=s;q++)for(let i=0;i<=e;i++){
  const v=Array((s+2)*D).fill(0);for(let j=0;j<D;j++){v[q*D+j]=W[i][j];v[(q+1)*D+j]=U[i][j];}C.push(v);
 }
 const R=[];for(let v of C){for(const [i,u] of R){const x=v[i];if(x)for(let j=i;j<v.length;j++)v[j]=M(v[j]-x*u[j],p);}
  const i=v.findIndex(x=>x);if(i>=0){const x=inv(v[i]);R.push([i,v.map(y=>M(x*y,p))]);}
 }
 return C.length-R.length;
}
let checked=0,eq=0,example=null,maxs=0;
for(let n=0;n<1800;n++){
  let p=[5,7,11,13,17][rnd(9)%5],d=3+rnd(p-3),s=1+rnd(d-2),e=rnd(p),b=1+rnd(p-1);
  let m=p*(d-1),L=rnd((d-s-1)*p+1),T=m+e-L;if(T<2)continue;
  const A=1+rnd(T-1),B=T-A;
  const bound=L+(s+1)*p;
  let k=Math.floor(bound/d)+1;
  if(k<=p){if(cutoff(p,d,s,e,A,B,k,b))throw Error(JSON.stringify({p,d,s,e,A,B,k,b}));maxs=Math.max(s,maxs);checked++;}
  if(bound%d===0){k=bound/d;const nullity=cutoff(p,d,s,e,A,B,k,b);if(nullity&&!example)example={p,d,s,e,A,B,k,b,nullity};eq++;}
}
console.log(JSON.stringify({checked,eq,maxs,example}));
