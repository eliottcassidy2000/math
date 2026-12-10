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

function update(M,x,p){const [a,b,c,d]=x;return [0,4,8,12].map(i=>mod(M[i]*a+M[i+1]*b+M[i+2]*c+M[i+3]*d,p));}
for(const [p,t,g,cap] of [[383,21517662720,7680,25000],[479,17547724160,640,25000]]){
 const M=t/g,J=power(g,p),D=power(t,p*p).slice(0,4).map((x,i)=>mod((x-I[i])/p,p));
 let s=[1,0,4,1],u=[1,0,8,1],max=0,sum=0,fail=null;
 for(let a=0;a<g;a++,s=update(K,s,p),u=update(K,u,p)){
  let [r,v,w,z]=s,[r2,v2,w2,z2]=u,got=new Uint8Array(p), count=0,j=0;
  for(;j<cap&&count<p;j++){
   if(!got[r]&&mod(D[0]*r+D[1]*v+D[2]*w+D[3]*z,p)){got[r]=1;count++}
   if(!got[r2]&&mod(D[0]*r2+D[1]*v2+D[2]*w2+D[3]*z2,p)){got[r2]=1;count++}
   [r,v,w,z]=[mod(J[0]*r+J[1]*v+J[2]*w+J[3]*z,p),mod(J[4]*r+J[5]*v+J[6]*w+J[7]*z,p),mod(J[8]*r+J[9]*v+J[10]*w+J[11]*z,p),mod(J[12]*r+J[13]*v+J[14]*w+J[15]*z,p)];
   [r2,v2,w2,z2]=[mod(J[0]*r2+J[1]*v2+J[2]*w2+J[3]*z2,p),mod(J[4]*r2+J[5]*v2+J[6]*w2+J[7]*z2,p),mod(J[8]*r2+J[9]*v2+J[10]*w2+J[11]*z2,p),mod(J[12]*r2+J[13]*v2+J[14]*w2+J[15]*z2,p)];
  }
  if(count!==p){fail={a,missing:got.reduce((l,x,i)=>x?l:l.concat(i),[])};break}
  sum+=j;max=Math.max(max,j);
 }
 if(fail||max!==(p===383?3243:3802))throw [p,fail,max];console.log({p,g,M,max,sum});
}
const form=[1,0,0,1], expected=[17,15,29,3,25,7,5,27,1,31,13,19,9,23,21,11];
for(let a=32;a<48;a++){
 let h=[0,1,2].map(j=>update(power(a+16*j,128),form,128)[0]);
 if(h[0]%32!==expected[a-32]||mod(h[1]-h[0],64)!==32||mod(h[2]-2*h[1]+h[0],128)!==0)throw [a,h];
}
function sp(p,m){let a=2,r=1;for(;m;m=Math.floor(m/2),a=a*a%p)if(m%2)r=r*a%p;return r;}
const P=[2,3,5,37,41,53,509,653,691,1031,1283,1579,1811,1831,131,433,563];
for(const [p,q] of [[383,191],[479,239]])if(sp(p,q)!==1||P.some(r=>r%q===0||(r-1)%q===0))throw [p,q];
console.log("dyadic and suffix clock checks passed");
