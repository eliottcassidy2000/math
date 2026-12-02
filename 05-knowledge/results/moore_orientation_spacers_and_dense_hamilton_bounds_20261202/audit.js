
const n=3250n,d=57n,r=657n,k=817n;
const c0=50n*(n*n-1n)/6n-n*d*d/2n,delta=d*(n-2n)+n*d/2n;
function cert(s){
 const num=460n*s*(s*s-1n)-15n*(2n*n-s)*(s-1n)*(5n*s+2n)-24n*n*d*d*s;
 return num/(48n*n);
}
let top=2n**r*3n**(k-r),bot=1n;
for(let i=0n;i<r;i++){
 const a=cert(n-3n*i),b=c0-3n*i*delta,m=a>b?a:b;
 if(m<=0n)throw Error("nonpositive");
 top*=m;bot*=k-i;
}
if(top<=10n**3227n*bot||top>=10n**3228n*bot)throw Error("wrong digit claim");
console.log({r:Number(r),triangleBoundAtFull:Number(c0),incidenceCap:Number(delta),lowerBoundFloorDigits:(top/bot).toString().length});
const N=Number(n),D=Number(d),lf=[0];
for(let i=1;i<=N;i++)lf.push(lf[i-1]+Math.log10(i));
const g=i=>lf[i]/i;
const sparse=g(N)+N/2*(g(29)+g(30));
let dense=g(N);
for(let j=1;j<=N;j++)dense+=g(Math.max(Math.max(1,j-D),Math.min(Math.min(N,j+D),j<=N/2?N/2:N/2+1)));
console.log({sparseLog10Upper:sparse,denseLog10Upper:dense});


const range=n=>Array.from({length:n},(_,i)=>i);
function* perms(a,k=0){if(k===a.length){yield a;return;}for(let i=k;i<a.length;i++){[a[i],a[k]]=[a[k],a[i]];yield*perms(a,k+1);[a[i],a[k]]=[a[k],a[i]];}}
function Pgraph(){const V=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)V.push([i,j]);return V.map(a=>V.map((b,j)=>a.some(x=>b.includes(x))?0:1<<j).reduce((x,y)=>x|y,0));}
const Cgraph=range(5).map(i=>(1<<((i+1)%5))|(1<<((i+4)%5)));
function sparse(G){
 const n=G.length, edges=range(n).flatMap(i=>range(n).flatMap(j=>i<j&&(G[i]>>j&1)?[[i,j]]:[]));
 const k=new Map(edges.flatMap(([i,j],o)=>[[n*i+j,1<<o],[n*j+i,0]]));
 const paths=[];
 function dfs(v,used,mask,bits){
  if(mask===(1<<n)-1){paths.push([used,bits]);return;}
  let u=G[v]&~mask;
  while(u){const b=u&-u,w=31-Math.clz32(b);u^=b;const m=k.get(n*v+w);dfs(w,used|(m||k.get(n*w+v)),mask|b,bits|m);}
 }
 for(let i=0;i<n;i++)dfs(i,0,1<<i,0);
 const count=new Uint16Array(1<<edges.length);
 for(const [used,fixed] of paths){let opt=((1<<edges.length)-1)^used,z=opt;for(;;){count[z|fixed]++;if(!z)break;z=(z-1)&opt;}}
 const h={};for(const v of count)h[v]=(h[v]??0)+1;
 return {undirected:paths.length/2,spectrum:h};
}
function dense(G){
 const n=G.length, A=new Uint16Array(n),D=new Uint32Array(n*(1<<n)),seen=new Set(),h={};
 for(const p of perms(range(n))){
  A.fill(0);
  let key=0,place=0;
  for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){let b=G[p[i]]>>p[j]&1;if(b)key+=2**place;place++;if(b)A[j]|=1<<i;else A[i]|=1<<j;}
  if(seen.has(key))continue;seen.add(key);
  D.fill(0);for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;
  const full=(1<<n)-1;
  for(let s=1;s<=full;s++){
   let v=s;while(v){const b=v&-v,i=31-Math.clz32(b);v^=b;
    const z=D[s*n+i];if(!z)continue;let adj=A[i]&~s;while(adj){let b=adj&-adj,j=31-Math.clz32(b);adj^=b;D[(s|b)*n+j]+=z;}
   }
  }
  const t=D.slice(full*n).reduce((x,y)=>x+y,0);
  h[t]=(h[t]??0)+1;
 }
 const keys=Object.keys(h).map(Number).sort((a,b)=>a-b);
 return {boards:seen.size,distinct:keys.length,min:keys[0],max:keys.at(-1),extremalMultiplicity:[h[keys[0]],h[keys.at(-1)]],hist:n===5?h:undefined};
}
for(const G of [Cgraph,Pgraph()])console.log({n:G.length,sparse:sparse(G),dense:dense(G)});
