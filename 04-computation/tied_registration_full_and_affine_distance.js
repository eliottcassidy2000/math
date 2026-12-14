
const perms=v=>v.length?v.flatMap((a,i)=>perms(v.filter((_,j)=>i!==j)).map(p=>[a,...p])):[[]];
const F4=(a,b)=>{let x=(b&1)?a:0;if(b&2){let y=a<<1;if(y&4)y^=7;x^=y;}return x;};
function aff(n){const V=[];for(let a=1;a<n;a++)for(let b=0;b<n;b++)V.push(Array.from({length:n},(_,x)=>n===4?F4(a,x)^b:(a*x+b)%n));return V;}
function stat(n,m,p){const b=(i,j)=>(m>>>(i*n+j))&1;let t=0,s=0;
 for(let i=0;i<n;i++){t+=b(i,p[i]);for(let j=0;j<n;j++)s+=b(i,p[j])*b(j,p[i]);}
 return t*(n*n+1)+s;
}
const dist=(a,b)=>a.reduce((s,x,i)=>s+ +(x!==b[i]),0);
const out=[];
for(const n of [3,4]){
 const all=perms(Array.from({length:n},(_,i)=>i)),B=aff(n),codes=new Map(),maps=B.map(()=>new Map());
 for(let M=0;M<2**(n*n);M++){
  const f=all.map(p=>stat(n,M,p)).join(','),h=B.map(p=>stat(n,M,p)),g=h.join(',');
  if(codes.has(g)&&codes.get(g)!==f)throw Error('affine invisible');
  if(codes.has(g))continue;
  codes.set(g,f);
  for(let j=0;j<B.length;j++){
   const u=h.filter((_,i)=>i!==j).join(',');
   if(maps[j].has(u))throw Error('distance one');
   maps[j].set(u,g);
  }
 }
 let fd=null;if(n===3){fd=Infinity;const V=[...codes.values()].map(v=>v.split(','));for(let i=0;i<V.length;i++)for(let j=0;j<i;j++)fd=Math.min(fd,dist(V[i],V[j]));}
 const Q=Array.from({length:n},(_,i)=>i), W=Q.map(i=>n===4?i^1:(i+1)%n);
 const binary=p=>p.reduce((s,x,i)=>s|(1<<(i*n+x)),0),x=binary(Q),y=binary(W);
 if(dist(B.map(p=>stat(n,x,p)),B.map(p=>stat(n,y,p)))!==2)throw Error('affine upper');
 const f1=all.map(p=>stat(n,0,p)),f2=all.map(p=>stat(n,1,p));
 if(dist(f1,f2)!==all.length/n)throw Error('full upper');
 out.push({n,distinct:codes.size,affine:B.length,affineDistance:2,fullAt3:fd});
}
console.log(JSON.stringify(out));