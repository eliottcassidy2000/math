const K=[5,-5,27,-22,1,-1,6,-6,5,-4,29,-20,1,-1,7,-6], I=K.map((_,i)=>+(i%5===0));
const mod=(x,p)=>(x%p+p)%p, gcd=(a,b)=>b?gcd(b,a%b):a;
function mul(A,B,p){return A.map((_,j)=>{let s=0;for(let k=0;k<4;k++)s+=A[4*(j>>2)+k]*B[4*k+j%4];return mod(s,p);});}
function power(t,p){let A=K,B=I;for(;t;t=Math.floor(t/2),A=mul(A,A,p))if(t%2)B=mul(A,B,p);return B;}
function factors(n){let s=[];for(let d=2;d*d<=n;d++)if(n%d===0){s.push(d);while(n%d===0)n/=d;}if(n>1)s.push(n);return s;}
function polyMul(a,b,p){let c=Array(7).fill(0);for(let i=0;i<4;i++)for(let j=0;j<4;j++)c[i+j]=mod(c[i+j]+a[i]*b[j],p);
 const f=[8,-31,37,27];for(let k=6;k>=4;k--)for(let j=0;j<4;j++)c[k-4+j]=mod(c[k-4+j]+c[k]*f[j],p);return c.slice(0,4);}
function xp(t,p){let a=[0,1,0,0],b=[1,0,0,0];for(;t;t=Math.floor(t/2),a=polyMul(a,a,p))if(t%2)b=polyMul(a,b,p);return b;}
function pgcd(a,b,p){const clean=v=>{while(v.length&&v.at(-1)===0)v.pop();return v;};a=clean(a.slice());b=clean(b.slice());while(b.length){let inv=1;while(inv*b.at(-1)%p!==1)inv++;while(a.length>=b.length){let q=a.at(-1)*inv%p,d=a.length-b.length;for(let i=0;i<b.length;i++)a[d+i]=mod(a[d+i]-q*b[i],p);clean(a);}[a,b]=[b,a];}return a.length-1;}
function irreducible(p){const f=[-8,31,-37,-27,1].map(x=>mod(x,p));return [p,p*p].every(t=>{const q=xp(t,p);q[1]=mod(q[1]-1,p);return pgcd(f,q,p)===0;});}
function primeOrder(p){let t=p**4-1;for(const l of factors(t))while(t%l===0&&power(t/l,p).every((x,i)=>x===I[i]))t/=l;return t;}
function shared(t,P){for(const q of factors(t))if(!P.includes(q))while(t%q===0)t/=q;return t;}
function nonscalar(p,t){const M=power(t,p*p).map((x,i)=>mod((x-I[i])/p,p));return M.some((x,i)=>x!==(i%5===0?M[0]:0));}

const z=[0,0,0,0];
function add(a,b,p){return a.map((u,i)=>mod(u+b[i],p))}
function pow(a,e,p){let b=[1,0,0,0];for(;e;e=Math.floor(e/2),a=polyMul(a,a,p))if(e%2)b=polyMul(a,b,p);return b}
function sp(a,e,p){let b=1;a=mod(a,p);for(;e;e=Math.floor(e/2),a=a*a%p)if(e%2)b=b*a%p;return b}
function tr(a,p){let b=a.slice();for(let i=1;i<=3;i++){a=pow(a,p,p);b=add(a,b,p)}if(b[1]||b[2]||b[3])throw "trace";return b[0]}
function solve(A,p){for(let i=0;i<4;i++){let j=i;while(!A[j][i])j++;[A[i],A[j]]=[A[j],A[i]];
 const u=sp(A[i][i],p-2,p);
 A[i]=A[i].map(z=>z*u%p);
 for(let j=0;j<4;j++)if(j!==i){let c=A[j][i];A[j]=A[j].map((z,k)=>mod(z-c*A[i][k],p));}
 }return A.map(row=>row[4])}
function coords(p,t,x){
 const D=power(t,p*p).slice(0,4).map((z,i)=>mod((z-I[i])/p,p));
 let u=x.slice(),out=[],slope=[];
 for(let j=0;j<4;j++){
  out.push(mod(u[0],p));slope.push(mod(D.reduce((s,d,i)=>s+d*u[i],0),p));
  u=I.slice(0,4).map((_,i)=>mod(K.slice(4*i,4*i+4).reduce((s,a,k)=>s+a*u[k],0),p));
 }
 const T=I.slice(0,4).map((_,i)=>I.slice(0,4).map((_,j)=>tr(xp(i+j,p),p)));
 return [solve(T.map((l,i)=>l.concat(out[i])),p),solve(T.map((l,i)=>l.concat(slope[i])),p)];
}

function ord(p){let t=p**4-1;for(const l of new Set([...factors(p-1),...factors(p+1),...factors(p*p+1)]))while(t%l===0&&power(t/l,p).every((x,i)=>x===I[i]))t/=l;return t;}
function vec(M,x,p){const [a,b,c,d]=x;return [0,4,8,12].map(i=>mod(M[i]*a+M[i+1]*b+M[i+2]*c+M[i+3]*d,p));}
const seed=[1,0,4,1], old=[2,3,5,13,19,37,41,137,1723,53,7,409];
for(const p of [509,653,691,1031,1283,1579,1811,1831])old.push(p,...factors(ord(p)));
for(let [p,t,g,cap] of [[131,147249960,1560,1597],[433,1952895840,3360,5877],[563,16744891160,11240,7943]]){
 if(old.includes(p)||!irreducible(p)||ord(p)!==t||shared(t,old)!==g)throw ["clock",p];
 const J=power(g,p), A=power(t,p*p).slice(0,4).map((z,i)=>mod((z-I[i])/p,p));
 let max=0,total=0;
 for(let a=0,x=seed;a<g;a++,x=vec(K,x,p)){
  const bit=new Uint8Array(p);let [r,s,w,z]=x,found=0,j=0;
  for(;j<cap&&found<p;j++){
   if(!bit[r]&&mod(A[0]*r+A[1]*s+A[2]*w+A[3]*z,p)){bit[r]=1;found++;}
   [r,s,w,z]=[mod(J[0]*r+J[1]*s+J[2]*w+J[3]*z,p),mod(J[4]*r+J[5]*s+J[6]*w+J[7]*z,p),mod(J[8]*r+J[9]*s+J[10]*w+J[11]*z,p),mod(J[12]*r+J[13]*s+J[14]*w+J[15]*z,p)];
  }
  if(found!==p)throw [p,a,found];
  max=Math.max(max,j);total+=j;
 }
 if(max!==cap)throw [p,max];
 old.push(p,...factors(t));console.log({p,t,g,max,total});
}
for(const [p,t,g,j,nn,expected] of [[383,21517662720,7680,232,342,[347,173,274,11]],[479,17547724160,640,118,73,[478,0,0,0]]]){
 const M=t/g,S=gcd(M,p-1),k=M/S;
 if(!irreducible(p)||ord(p)!==t||(p-1)*(p*p+1)%M)throw ["norm setup",p];
 const [a]=coords(p,t,seed),u=polyMul(a,xp(j,p),p),N=pow(u,p*p+1,p);
 const y=xp(p*p+1,p), yp=pow(y,p,p),d=y.map((v,i)=>mod(v-yp[i],p));
 if(!d.some(Boolean)||pow(d,p,p).some((s,i)=>mod(s+d[i],p)))throw ["relative trace",p];
 const test=pow(polyMul(d,pow(u,p**4-2,p),p),k*(p-1),p);
 if(N.join()!==[nn,0,0,0].join()||test.join()!==expected.join())throw [p,N,test];
 console.log({p,j,N,test});
}
