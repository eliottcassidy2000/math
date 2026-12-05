
const P=[116,101,248,163,42,64,152,51], G=[42,32,27,2,43,12,63];
const bank=[G,[126,28,8,16,36,78,30],[126,12,8,16,38,78,30],[78,68,72,82,103,79,0],[70,68,72,83,103,79,0],[106,108,105,112,103,64,0],[126,124,40,48,36,64,28],[126,84,88,82,96,78,0]];
function prep(A){
 const n=A.length,size=1<<n,U=size-1,rev=A.map((_,i)=>A.reduce((z,v,j)=>z|((v>>i&1)<<j),0));
 function dp(B){const z=Array.from({length:size},()=>new Int32Array(n));
 for(let i=0;i<n;i++)z[1<<i][i]=1;
 for(let s=1;s<U;s++)for(let i=0;i<n;i++)if(z[s][i]){let v=B[i]&~s;while(v){let a=v&-v;v^=a;z[s|a][31-Math.clz32(a)]+=z[s][i];}}
 return z;}
 const E=dp(A),S=dp(rev),h=E.map((x,i)=>i?x.reduce((a,b)=>a+b):1);
 const w=Array(size).fill(0);for(let s=0;s<=U;s++)for(let t=s;;t=(t-1)&s){w[s]+=h[t]*h[s^t];if(!t)break;}
 const D=A.map((_,i)=>E.reduce((s,r,j)=>s+r[i]*w[U^j],0));
 return {D,h:h[U],q2:w[U],q3:h.reduce((s,x,i)=>s+x*w[U^i],0),row(x){
 const N=new Float64Array(9),M=new Float64Array(9);
 const F=E.map((z)=>z.reduce((s,v,i)=>s+((x>>i&1)?0:v),0));const L=S.map((z)=>z.reduce((s,v,i)=>s+((x>>i&1)?v:0),0));
 for(let i=0;i<=U;i++){const e=i?[0,F[i],h[i]-F[i]]:[1,0,0];let t=U^i;for(let o=t;;o=(o-1)&t){
 const f=o?[0,L[o],h[o]-L[o]]:[1,0,0],r=t^o;
 for(let j=0;j<3;j++)for(let k=0;k<3;k++)if(e[j]&&f[k]){const a=e[j]*f[k];M[3*j+k]+=a*h[r];if(!r)N[3*j+k]+=a;}
 if(!o)break;
 }}
 return [N,M];}};
}
function mul(A,B){let C=new Float64Array(9);for(let i=0;i<9;i++)if(A[i])for(let j=0;j<9;j++)if(B[j])C[3*(j>=3?j/3|0:i/3|0)+(i%3||j%3)]+=A[i]*B[j];return C;}
const p=prep(P), ps=[130,9].map(v=>p.row(v));
function H([N,M]){return N[3]+N[4]+N[6]+N[7]+N[1]+N[4]+M[0]+2*M[1]+M[3]+2*M[4];}
const blocks=bank.map(prep);
const all=blocks.flatMap((b,type)=>{const sums=Array.from({length:128},(_,x)=>b.D.reduce((v,d,i)=>v+(x>>i&1)*d,0));return sums.map((u,x)=>{
 const d=[...new Set(sums.map(v=>(u-v)/3).filter(Number.isInteger))];
 const z=Array.from({length:159},()=>[]); for(const v of d) z[(v%159+159)%159].push(v);
 return {type,x,d:new Set(d),z,mat:b.row(x)};
})});
function one(a,f){return H([mul(ps[f][0],a.mat[0]),mul(ps[f][1],a.mat[1])]);}
function pairs(a){return ps.map(p=>[mul(p[0],a.mat[0]),mul(p[1],a.mat[1])]);}
const mod=(v,m)=>(v%m+m)%m;
function stats(z){const y=[...z].sort((a,b)=>a-b);let min=Infinity,max=0,edge,minedge;for(let j=1;j<y.length;j++){let d=y[j]-y[j-1];if(d>max){max=d;edge=[y[j-1],y[j]]}if(d<min){min=d;minedge=[y[j-1],y[j]]}}return {n:y.length,lo:y[0],hi:y.at(-1),min,max,edge,minedge};}

const assert=(condition,message)=>{if(!condition)throw Error(message);};
assert([13,77,50,114].map(x=>one(all[x],0)).join()==='65239311,68544903,64564797,67966353','independent subset-DP benchmarks');
const key=a=>a.mat.flatMap(z=>[...z]).join(',');
assert(new Set(all.map(key)).size===672,'distinct transfer rows');
assert(new Set(all.filter(a=>a.x===127).map(key)).size===1,'all-win suffix row');
const targets=[0,1,-1,81,-81,1296,-1296];
for(const R of targets.slice(0,5)){
 let z=new Set(),both=new Set();for(const a of all)if(a.d.has(R)){z.add(one(a,0));both.add(one(a,0)).add(one(a,1));}
 console.log('k=1',R,stats(z),stats(both));
}
const biggest=Math.max(...all.flatMap(a=>[one(a,0),one(a,1)]));
assert(biggest===110002239,'one-block maximum');
const vv=targets.map(()=>[new Set(),new Set()]);
for(const a of all){
 const pp=pairs(a);
 const ds=targets.map(R=>a.z[mod(R*10,159)].map(d=>(R-16*d)/159).filter(d=>Number.isInteger(d)&&Math.abs(d)<=81));
 if(ds.every(t=>!t.length))continue;
 for(const b of all){
  const ids=[];for(let j=0;j<targets.length;j++)if(ds[j].some(d=>b.d.has(d)))ids.push(j);
  if(ids.length){
   const f=H([mul(pp[0][0],b.mat[0]),mul(pp[0][1],b.mat[1])]);const g=H([mul(pp[1][0],b.mat[0]),mul(pp[1][1],b.mat[1])]);
   assert(f%3===0&&g%3===0,'two-block divisibility');
   for(const j of ids){vv[j][0].add(f);vv[j][1].add(f).add(g);}
  }
 }
}
assert(stats(vv[0][1]).min===6&&stats(vv[1][1]).max===26559851454,'two-block gaps');
for(let i=0;i<targets.length;i++)console.log('k=2',targets[i],vv[i].map(stats));

function canon(A){
 const n=A.length;
 const pop=x=>{let t=0;for(;x;x&=x-1)t++;return t;};
 const d=A.map(pop),ord=[...d.keys()].sort((i,j)=>d[i]-d[j]),groups=[];for (const i of ord){if(!groups.length||d[groups.at(-1)[0]]!==d[i])groups.push([]);groups.at(-1).push(i);}
 let mn=Infinity;
 function inc(g,j,x){if(g===groups.length){
 let b=0,v=0;for(let i=0;i<n;i++)for(let k=i+1;k<n;k++,b++)v|=(A[x[i]]>>x[k]&1)<<b;
 mn=Math.min(mn,v);return;
 }
 const G=groups[g];
 for(let a=0;a<G.length;a++)if(!(j>>a&1)){
 const m=j|1<<a;x.push(G[a]);if(m===(1<<G.length)-1)inc(g+1,0,x);else inc(g,m,x);x.pop();}
 }
 inc(0,0,[]);return mn;
}
let L=[[0]],N=[1];
for(let n=1;n<7;n++){
 const M=new Map;
 for(const a of L)for(let x=0;x<(1<<n);x++){
 const b=[...a.map((v,i)=>v|((~x>>i&1)<<n)),x], code=canon(b);
 if(!M.has(code))M.set(code,b);
 }
 L=[...M.values()];N.push(L.length);
}
const groups=new Map;for(const a of L){const z=prep(a); const k=z.q2+','+z.q3;if(!groups.has(k))groups.set(k,[]);groups.get(k).push({a,h:z.h,D:z.D});}

assert(N.join()==='1,1,2,4,12,56,456','unlabeled tournament counts');
const old=groups.get('432,4293');
assert(old.length===7&&old.every(w=>w.h===15),'same-radix rigidity');
const uniqD=xs=>[...new Set(xs.map(a=>[...a.D].sort((a,b)=>a-b).join(',')))].sort().join(';');
assert(uniqD(old)===uniqD(blocks),'bank agrees with exhaustive digit profile atlas');
console.log('seven-vertex atlas',N,old);
