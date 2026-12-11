// Default: rotation quotient widths 9, 11, 13, 15, 16. Set RAW=1 for independent labeled traversal.
if(process.env.RAW==='1'){
function census(n){
 const N=3**n,P=Array.from({length:n},(_,i)=>3**i),f=new Int32Array(N),d=new Uint32Array(N),Q=new Uint32Array(N);
 for(let b=0;b<N;b++){
   let z=0,x=b,t=x%3;const a=t===2;
   for(let i=0;i<n;i++){x=Math.floor(x/3);const q=i===n-1?a:x%3===2;const r=(t!==0)^q;z+=(r?2:+(t===2))*P[i];t=x%3;}
   f[b]=z;d[z]++;
 }
 let L=0;for(let v=0;v<N;v++)if(!d[v])Q[L++]=v;
 for(let k=0;k<L;k++){const w=f[Q[k]];if(--d[w]===0)Q[L++]=w;}
 const phase=[],prev=[],mass=[],cycles=[];
 for(let v=0;v<N;v++)if(d[v]){
   const off=phase.length,word=[];let w=v;
   do{word.push(w);w=f[w];}while(w!==v);
   for(let j=0;j<word.length;j++){
      const x=word[j],id=off+j;f[x]=-1-id;d[x]=0;phase[id]=x;prev[id]=off+(j+word.length-1)%word.length;mass[id]=1;
   }
   cycles.push({off,len:word.length});
 }
 let D=0;
 for(let k=L-1;k>=0;k--){
  const v=Q[k],w=f[v],id=prev[-1-f[w]];
  f[v]=-1-id;mass[id]++;d[v]=d[w]+1;D=Math.max(D,d[v]);
 }
 const g=(a,b)=>b?g(b,a%b):a;
 const rot=v=>3*(v%P[n-1])+Math.floor(v/P[n-1]);
 let M=0;const out=[];
 for(const {off,len} of cycles){
   let v=phase[off],rotations=0,step=len;
   for(let i=1;i<=n;i++){
      v=rot(v);let j=-1-f[v]-off;
      if(j>=0&&j<len){rotations++;step=g(step,j);}
   }
   const m=mass.slice(off,off+len);let mx=Math.max(...m);M=Math.max(M,mx);
   for(let j=0;j<len;j++)if(m[j]!==m[j%step])throw Error('holonomy');
   out.push({len,basin:m.reduce((a,b)=>a+b,0),min:Math.min(...m),max:mx,step,rotations,distinct:new Set(m).size,w:phase[off+m.indexOf(mx)].toString(3).padStart(n,'0')});
 }
 return {n,D,phase:phase.length,M,cycles:out.sort((a,b)=>b.basin-a.basin).slice(0,9)};
}
for(const n of [9,11,13,15])console.log(JSON.stringify(census(n)));
}else{
function necklace(n){
 const P=Array.from({length:n},(_,i)=>3**i),C=[],r=[],A=new Int8Array(n+1),idx=new Map();
 function gen(t,p){
  if(t>n){if(n%p===0){let x=0;for(let i=1;i<=n;i++)x=3*x+A[i];idx.set(x,C.length);C.push(x);r.push(p);}return;}
  A[t]=A[t-p];gen(t+1,p);
  for(let j=A[t-p]+1;j<3;j++){A[t]=j;gen(t+1,t);}
 }
 gen(1,1);
 const N=C.length,F=new Int32Array(N),D=new Int32Array(N),W=Uint32Array.from(r),Q=new Int32Array(N);
 const forward=b=>{let z=0,x=b,t=x%3;const a=t===2;for(let i=0;i<n;i++){
   x=Math.floor(x/3);const q=i===n-1?a:x%3===2;z+=((t!==0)^q?2:+(t===2))*P[i];t=x%3;
 }return z;};
 const rot=v=>3*(v%P[n-1])+Math.floor(v/P[n-1]);
 for(let i=0;i<N;i++){
   let y=forward(C[i]),b=y,z=rot(y);
   while(z!==y){b=Math.min(b,z);z=rot(z);}
   const j=idx.get(b);if(j===undefined||r[i]%r[j])throw Error('quotient edge');
   F[i]=j;D[j]++;
 }
 let L=0;for(let i=0;i<N;i++)if(!D[i])Q[L++]=i;
 let dep=0;
 const H=new Uint32Array(N); // longest feeder depth
 for(let k=0;k<L;k++){const i=Q[k],j=F[i];H[j]=Math.max(H[j],H[i]+1); if(--D[j]===0)Q[L++]=j;}
 // After reaching a cycle, backshift by the distance to keep one fixed clock frame.
 const rep=new Int32Array(N),prev=new Int32Array(N);
 const cycles=[];
 for(let i=0;i<N;i++)if(D[i]&&!rep[i]){
  let j=i,l=0;do{const nxt=F[j];prev[nxt]=j;rep[j]=j+1;dep=Math.max(dep,H[j]);l++;j=nxt;}while(j!==i);
  cycles.push([i,l]);
 }
 for(let k=L-1;k>=0;k--){const i=Q[k],j=prev[rep[F[i]]-1];rep[i]=j+1;W[j]+=r[i];}
 let M=0, label, mass=0,survivors=0,rows=[];
 for(const [i,l] of cycles){
  let j=i,k=0,sum=0,min=Infinity,max=0,word,types=new Set();
  do{if(W[j]%r[j])throw Error('orbit mass');const z=W[j]/r[j];sum+=W[j];k++;survivors+=r[j];
   min=Math.min(min,z);types.add(z);if(z>max){max=z;word=C[j].toString(3).padStart(n,'0');}
   j=F[j];
  }while(j!==i);
  if(k!==l)throw Error('cycle length');
  mass+=sum;if(max>M){M=max;label=word;}
  rows.push({quotient:l,orbitSize:r[i],sum,min,max,distinct:types.size,word});
 }
 if(mass!==3**n)throw Error('mass');
 return {n,N,dep,survivors,M,label,rows:rows.sort((a,b)=>b.sum-a.sum).slice(0,5)};
}
for(const n of [9,11,13,15,16])console.log(JSON.stringify(necklace(n)));
}
