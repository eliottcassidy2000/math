
import fs from 'node:fs';
function make(second) {

const print=()=>{}, text=print;

const id=Array.from({length:81},(_,i)=>i), mod=x=>(x%3+3)%3,V=id.map(i=>[0,1,2,3].map(j=>Math.floor(i/3**j)%3)), idx=x=>x.reduce((s,y,j)=>s+mod(y)*3**j,0),sub=(i,j)=>idx(V[i].map((v,k)=>v-V[j][k])),add=(i,j)=>idx(V[i].map((v,k)=>v+V[j][k])),Q=([a,b,c,d])=>mod(a*b+c*c+d*d);
const adj=(i,j)=>i!==j&&Q(V[sub(i,j)])===0;
let n=0, edge=id.map(()=>[]), E=[];for(let x of id)for(let y of id)if(x<y&&adj(x,y)){const p=1n<<BigInt(n++);edge[x][y]=[p,0n];edge[y][x]=[0n,p];E.push([x,y]);}
const plus=([a,b],[c,d])=>[((~(a|b))&c)|(a&(~(c|d)))|(b&d),((~(a|b))&d)|(b&(~(c|d)))|(a&c)];
const neg=([a,b])=>[b,a]; const zero=[0n,0n]; const piv=new Map, R=[];
function push(row){let z=row;while(z[0]||z[1]){let u=z[0]|z[1], p=u&(-u),w=piv.get(p);if(z[1]&p)z=neg(z);if(w) z=plus(z,neg(w));else {piv.set(p,z);R.push(z);return true;}}return false;}
const tri=[];for(let x of id)for(let y of id)if(x<y&&adj(x,y))for(let z of id)if(y<z&&adj(y,z)&&adj(z,x))tri.push(plus(plus(edge[x][y],edge[y][z]),edge[z][x]));
tri.forEach(push); const tr=piv.size;
const moments=[];for(let x of id)for(let y of id)if(x<y&&!adj(x,y)){let row=zero;for(let z of id)if(adj(x,z)&&adj(z,y))row=plus(row,plus(edge[x][z],edge[z][y]));moments.push(row);}
if(second)moments.forEach(push);text({edges:n,triangles:tri.length,tr,moments:moments.length,totalRank:piv.size,dim:n-piv.size,dimAfterGauge:n-piv.size-80});

const queue=[0], seen=new Set([0]), parent=Array(81).fill(-1);for(let i=0;i<queue.length;i++)for(const y of id)if(!seen.has(y)&&adj(queue[i],y)){parent[y]=queue[i];push(edge[queue[i]][y]);seen.add(y);queue.push(y);}
const basisEdge=E.map((_,i)=>piv.get(1n<<BigInt(i))),free=E.map((_,i)=>i).filter(i=>!basisEdge[i]),K=free.length;
const toF=new Map(free.map((i,j)=>[i,j])),fb=free.map((_,i)=>1n<<BigInt(i)),eb=E.map((_,i)=>1n<<BigInt(i)), B=E.map(()=>zero), L=id.map(()=>[]);
for(let i=n-1;i>=0;i--)if(toF.has(i))B[i]=[fb[toF.get(i)],0n];else{
 const [p,m]=basisEdge[i];for(let j=i+1;j<n;j++)if(p&eb[j])B[i]=plus(B[i],neg(B[j]));else if(m&eb[j])B[i]=plus(B[i],B[j]);
}
E.forEach(([x,y],i)=>{L[x][y]=B[i];L[y][x]=neg(B[i]);});
const X=id.map(t=>{
 const pot=id.map(()=>zero);
 queue.slice(1).forEach(v=>{const u=parent[v];pot[v]=plus(pot[u],L[add(u,t)][add(v,t)]);});
 return free.map((e,j)=>{const [x,y]=E[e];return plus(plus(L[add(x,t)][add(y,t)],plus(pot[x],neg(pot[y]))),[0n,fb[j]]);});
});

const U=id.filter(j=>j&&j<sub(0,j)), dot=(x,a)=>mod(V[x].reduce((s,c,j)=>s+c*V[a][j],0));
function nullBasis(k,bb){
 const base=bb.map(b=>piv.get(b)), loc=base.map((x,i)=>x?-1:i).filter(x=>x>=0);
 const C=bb.map(()=>new Uint8Array(loc.length));loc.forEach((a,j)=>C[a][j]=1);
 for(let i=k-1;i>=0;i--)if(base[i]){const [p,m]=base[i];
  for(let j=i+1;j<k;j++)if((p|m)&bb[j])for(let t=0;t<loc.length;t++)C[i][t]=(C[i][t]+((p&bb[j])?2:1)*C[j][t])%3;
 }
 return C;
}
function coords([p,m],C){
 const l=new Uint8Array(C[0].length);
 for(let j=0;j<K;j++)if((p|m)&fb[j])for(let t=0;t<l.length;t++)l[t]=(l[t]+((p&fb[j])?1:2)*C[j][t])%3;
 return l;
}
function repPairs(H){
 const out=[];
 for(let x=0;x<81;x++)for(let y=x+1;y<81;y++)if(!adj(x,y)){
  const old=81*x+y;let min=true;for(const t of H){const s=add(x,t),v=add(y,t);if(81*Math.min(s,v)+Math.max(s,v)<old){min=false;break;}}
  if(min)out.push([x,y]);
 }
 return out;
}
function tests(H,C){
 return repPairs(H).map(([x,y])=>{const Ls=id.filter(z=>adj(x,z)&&adj(z,y)).map(z=>plus(L[x][z],L[z][y]));
  if(Ls.length!==6)throw Error("wedge");
  return Ls.slice(1).map(z=>coords(plus(z,neg(Ls[0])),C));
 }).filter(L=>L.some(l=>l.some(x=>x)));
}
function census(C,T){
 let survivors=0;const k=C[0].length, m=3**k,v=new Uint8Array(k);
 for(let s=1;s<m;s++){
  for(let i=0;i<k;i++){if(++v[i]<3)break;v[i]=0;}
  let ok=true;
  for(const L of T){
   let ct=0,mark=0;
   for(const l of L){let z=0;for(let j=0;j<k;j++)z+=l[j]*v[j];z%=3;
    if(z){if(!mark||z===mark){mark=z;ct++;}else {ok=false;break;}}
   }
   if(!ok|| (ct!==0&&ct!==3)){ok=false;break;}
  }
  if(ok)survivors++;
 }
 return survivors;
}


 const repr=Array.from({length:K},(_,i)=>1n<<BigInt(i));
 const E2=[];if(second)for(let i=0;i<K;i++)for(let j=i;j<K;j++)E2.push([i,j]);
 const bits=E2.map((_,i)=>1n<<BigInt(i)), out=[];
 for(let x=0;x<81;x++)for(let y=x+1;y<81;y++)if(!adj(x,y)){
  const routes=id.filter(z=>adj(x,z)&&adj(z,y)).map(z=>plus(L[x][z],L[z][y]));
  if(!second){out.push(routes.reduce(plus,zero));continue;}
  const R=routes.map(([a,b])=>repr.map(v=>a&v?1:b&v?2:0));
  let a=0n,b=0n;for(let t=0;t<E2.length;t++){const[i,j]=E2[t];let z=0;for(const r of R)z+=r[i]*r[j];z=z*(i===j?1:2)%3;if(z===1)a|=bits[t];if(z===2)b|=bits[t];}
  out.push([a,b]);
 }
 return {K:second?E2.length:K,out};
}
for(const second of [false,true]){const {K,out}=make(second),n=Math.ceil(K/64);const mask=(1n<<64n)-1n;
const content=[K,out.length,n,out.map(([a,b])=>Array.from({length:n},(_,i)=>{const j=64n*BigInt(i);return ((a>>j)&mask).toString(16)+" "+((b>>j)&mask).toString(16);}).join(" ")).join("\n")].join(" ");
fs.writeFileSync(second?'moment2.txt':'moment1.txt',content);console.log(K,out.length,n);
}
