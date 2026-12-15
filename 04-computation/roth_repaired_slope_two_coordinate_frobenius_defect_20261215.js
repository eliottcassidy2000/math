
const mod=(a,p)=>(a%p+p)%p;
function mul(a,b,p){const c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return p?c.map(x=>mod(x,p)):c;}
function evalp(a,t,p,k=0){let r=0n;for(let i=a.length-1;i>=0;i--)r=mod(r*t+a[i]*BigInt(i)**BigInt(k),p);return r;}
function eg(a,b){if(!b)return [a<0n?-a:a,a<0n?-1n:1n,0n];const [g,x,y]=eg(b,a%b);return [g,y,x-(a/b)*y];}
function repair(f){
const d=f.length-1,u=f.findIndex(x=>x),w=f.findLastIndex(x=>x)-u,g=f.slice(u,u+w+1);
const E=g.flatMap((c,e)=>c?[e]:[]),m=E.length;
const proj=E.map(a=>E.filter(e=>e!==a));
const B=E.map((a,i)=>Array.from({length:m},(_,j)=>g.map((c,e)=>c*proj[i].reduce((p,k)=>mul(p,[BigInt(e-k),1n]),[1n])[j])));
const k=E.map((a,i)=>B[i][0][a]);
const Q=[];
for(let a=0;a<m;a++)for(let b=a+1;b<m;b++)if(E[a]+u<=1&&E[b]+u>=d-1)Q.push([a,b,BigInt(E[b]-E[a])*k[a]*k[b]]);
if(!Q.length)return;
const top=Math.max(...Q.map(([a,b])=>E[b]));
let coeff=[],G=0n;for(const [a,b,c] of Q){const [g,x,y]=eg(G,c);coeff=coeff.map(z=>z*x);coeff.push(y);G=g;}
const A=Array.from({length:m},()=>Array(2*w+1).fill(0n));
Q.forEach(([a,b,c],i)=>{for(let j=1;j<m;j++)for(let e=0;e<=w;e++){
 A[j][e+top-E[b]]+=coeff[i]*k[a]*B[b][j][e];
 A[j][e+top-E[a]]-=coeff[i]*k[b]*B[a][j][e];
}});
return {A,G,top,Q};
}
const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a;};
function gdeg(a,b,p){a=trim(a);b=trim(b);while(b.length){const v=eg(b.at(-1),p)[1];for(let i=a.length-1;i>=b.length-1;i--){const q=mod(a[i]*v,p);for(let j=0;j<b.length;j++)a[i-b.length+1+j]=mod(a[i-b.length+1+j]-q*b[j],p);}const z=trim(a);a=b;b=z;}return a.length-1;}

function add(a,b,p,s=1n,n=0){const c=Array(Math.max(a.length,b.length+n)).fill(0n);a.forEach((x,i)=>c[i]=x);b.forEach((x,i)=>c[i+n]=mod(c[i+n]+s*x,p));return trim(c);}
const D=(a,p,j)=>trim(a.map((v,i)=>mod(v*BigInt(i)**BigInt(j),p)));
const pow=(a,n,p)=>{let b=[1n];while(n){if(n&1)b=mul(b,a,p);a=mul(a,a,p);n>>=1;}return trim(b);};
const C=(n,k)=>{let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v;};
let state=56217;const rng=n=>(state=(Math.imul(state,1664525)+1013904223)>>>0)%n;
const fs=[[11n,13n,1n,2n,13n,11n],[1n,1n,1n,1n],[-1n,0n,0n,1n]];
for(let t=0;t<24;t++){const f=Array.from({length:4+rng(5)},()=>BigInt(rng(23)-11));if(!f[0])f[0]=1n;if(!f.at(-1))f[f.length-1]=1n;fs.push(f);}
let poly=0,first=0,roots=0,sharp=0;
for(const f of fs){
 const {A,G,top}=repair(f);
 for(const p of [11n,13n,17n,23n]){
  const ip=Number(p),fm=f.map(x=>mod(x,p)),d=f.length-1;
  if(!fm[d]&&!fm[d-1])continue;if(gdeg([...fm],fm.slice(1).map((x,i)=>mod(x*BigInt(i+1),p)),p)>0)continue;
  const a=pow(f,ip,p*p),b=pow(f,ip,p);
  const H=a.map((c,i)=>{const x=mod((i%ip===0?(f[i/ip]??0n):0n)-c,p*p);if(x%p)throw Error("carry");return x/p;});
  const V=A.map((a,j)=>D(H,p,j+1));
  let plus=[],plain=[];
  for(let j=1;j<A.length;j++){
   const ap=Array(1+ip*(A[j].length-1)).fill(0n);A[j].forEach((v,i)=>ap[ip*i]=mod(v,p));
   plus=add(plus,mul(ap,V[j],p),p);
   plain=add(plain,mul(A[j],V[j],p),p);
  }
  if(add(plain,b,p,G,top).length)throw Error("unpowered identity");
  const delta=Array(ip+1).fill(0n);delta[1]=p-1n;delta[ip]=1n;
  const coeff=[[]];
  for(let n=1;n<A[1].length;n++){
   let term=[];
   for(let j=1;j<A.length;j++)term=add(term,mul(A[j].slice(n).map((c,i)=>mod(c*C(i+n,n),p)),V[j],p),p);
   coeff.push(term);
  }
  let rec=[];
  for(let j=coeff.length-1;j>=1;j--)rec=add(coeff[j],mul(delta,rec,p),p);
  if(add(add(plus,plain,p,-1n),mul(delta,rec,p),p,-1n).length)throw Error("Taylor defect");
  // Quotient is rec. Over a rational unit it is precisely its first defect slot.
  const der=D(add(plus,plain,p,-1n),p,1);
  for(let t=1n;t<p;t++){
   if(mod(t*evalp(coeff[1],t,p)+evalp(der,t,p),p))throw Error("first defect derivative");
   first++;
   if(!evalp(f,t,p)){
      if(evalp(rec,t,p))throw Error("root defect");roots++;
      const k=A.length-1;
      // Compare the coefficient of (t-a)^(p-k) in the original difference.
      const slope = mod((k%2?-1n:1n)*Array.from({length:k},(_,i)=>BigInt(i+1)).reduce((a,b)=>a*b,1n)*t**BigInt(k)*evalp(f,t,p,1)*evalp(A[k],t,p,1)*eg(t,p)[1],p);
      const sg=add(plus,plain,p,-1n),n=ip-k;let d0=0n;
      for(let i=n;i<sg.length;i++)d0=mod(d0+C(i,n)*sg[i]*t**BigInt(i-n),p);
      if(d0!==slope)throw Error(JSON.stringify({msg:"root-normalized defect",p:String(p),t:String(t),k,d0:String(d0),slope:String(slope)}));
      if(d0)sharp++;
    }
  }
  poly++;
 }
}
console.log(JSON.stringify({poly,first,roots,sharp}));
