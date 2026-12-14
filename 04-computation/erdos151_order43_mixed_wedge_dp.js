// Node.js: exhaustive J/H and DP over mixed rows, using exact integer counts.
const maximum=(w,extra)=>{
const P=[];for(let a=0;a<w;a++)for(let b=a+1;b<w;b++)P.push([a,b]);const x=9-w,N=37-2*w;const out={};
const n=2**P.length;
const index=Array.from({length:w},()=>Array(w).fill(-1));P.forEach(([a,b],i)=>index[a][b]=index[b][a]=i);
 const perms=[];function perm(A,Q){if(!Q.length){perms.push(P.map(([a,b])=>1<<index[A[a]][A[b]]));return;}for(const a of Q)perm([...A,a],Q.filter(b=>a!==b));}perm([],Array.from({length:w},(_,i)=>i));
 const seen=new Set,iso=[];for(let J=0;J<n;J++){if(seen.has(J))continue;
 const idx=P.map((_,i)=>i).filter(i=>J>>i&1);for(const f of perms)seen.add(idx.reduce((v,i)=>v|f[i],0));
 const A=Array(w).fill(0), DJ=Array(w).fill(0);let g=0;
 for(let i=0;i<P.length;i++)if(J>>i&1){const [a,b]=P[i];A[a]|=1<<b;A[b]|=1<<a;DJ[a]++;DJ[b]++;g++;}
 if(P.some(([a,b],i)=>(J>>i&1)&&(A[a]&A[b])))continue;
 for(let H=J;;H=(H-1)&J){
  let s=0;const d=Array(w).fill(0),C=Array(w).fill(0);
  P.forEach(([a,b],i)=>{if(H>>i&1){s++;d[a]++;d[b]++;C[a]|=1<<b;C[b]|=1<<a;}});
  if(!P.some(([a,b])=>{let X=C[a]&C[b];X&=X-1;X&=X-1;return X;})){
const f=Array(w+1).fill(Infinity);
 for(let S=0;S<1<<w;S++){
  let q=0,V=0;for(let i=0;i<w;i++)if(S>>i&1)q++;
  for(let i=0;i<P.length;i++){const[a,b]=P[i];if((S>>a&1)&&(S>>b&1))V+=Number(!(J>>i&1))+2*(H>>i&1);}f[q]=Math.min(f[q],V);
 }
 let D=[0];for(let i=0;i<x;i++){let R=Array(D.length+w).fill(Infinity);for(let q=0;q<D.length;q++)for(let e=0;e<=w;e++)R[q+e]=Math.min(R[q+e],D[q]+f[e]);D=R;}   const q=Math.max(0,2*(N+extra-s)-7*x), bill=d.reduce((a,v)=>a+v*(v-1)/2,0)+D[q],delta=8*w-2*g-bill;
   if(Number.isFinite(delta)&&(!out[s]||delta>out[s][0]))out[s]=[delta,J,H,q,g,bill];
  }
  if(!H)break;
 }
}
return out;};
const want=[-2,-6,-16];
for(let w=4;w<=6;w++){
 const A=maximum(w,0);
 const v=Math.max(...Object.values(A).map(x=>x[0]));
 if(v!==want[w-4])throw Error("margin "+w+": "+v);
}
