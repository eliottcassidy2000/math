function tileVals(n){
 let edges=[];for(let a=1;a<=n;a++)for(let b=a+1;b<=n;b++)edges.push([a,b]);
 const N=1<<edges.length;
 const parity=u=>{let b=0;for(;u;u&=u-1)b^=1;return b};
 let F=new Int32Array(N);
 for(let u=0;u<N;u++){
  const rows=Array(n).fill(0);edges.forEach(([a,b],t)=>{if(u>>t&1)rows[a-1]|=1<<(b-1)});
  for(let x=1;x<1<<n;x++){
   const i=31-Math.clz32(x&-x);
   let ok=true;for(let j=1;j<=i&&ok;j++)if(parity(rows[j-1]&x)!==0)ok=false;
   if(ok&&parity(rows[i]&x)===1)F[u]+=1<<(i+1);
  }
 }
 return F;
}
function matchingCurve(F){
 const N=F.length, bits=Math.round(Math.log2(N)),src=N,dst=N+1;
 let G=Array.from({length:N+2},()=>[]);
 function edge(u,v,c){const a={v,c,flow:0};const b={v:u,c:-c,flow:1};a.rev=b;b.rev=a;G[u].push(a);G[v].push(b);}
 const parity=u=>{let b=0;for(;u;u&=u-1)b^=1;return b};
 for(let u=0;u<N;u++)if(parity(u)===0){edge(src,u,0);for(let j=0;j<bits;j++){const v=u^(1<<j);edge(u,v,-((F[u]-F[v])**2))}}
 else edge(u,dst,0);
 let D=[0],val=0;
 while(D.length<=N/2){
  const dist=new Float64Array(N+2);dist.fill(Infinity);dist[src]=0;
  const parent=[],on=[],qu=[src];on[src]=true;
  for(let i=0;i<qu.length;i++){const u=qu[i];on[u]=false;
   for(const e of G[u])if(!e.flow&&dist[u]+e.c<dist[e.v]){dist[e.v]=dist[u]+e.c;parent[e.v]=e;if(!on[e.v]){on[e.v]=true;qu.push(e.v)}}
  }
  if(!parent[dst])throw "infeasible";
  for(let v=dst;v!==src;){const e=parent[v];e.flow=1;e.rev.flow=0;v=e.rev.v;}
  val-=dist[dst];D.push(val);
 }
 return D;
}
for(let n=2;n<=5;n++){
 const F=tileVals(n),D=matchingCurve(F),s=[...F].sort((a,b)=>a-b),G=[0];
 for(let i=0;i<s.length/2;i++)G.push(G.at(-1)+(s[i]-s[s.length-1-i])**2);
 let k=D.findIndex((d,k)=>d<G[k]);
 let best=D.indexOf(Math.max(...D));
 console.log({n,k,restricted:D[k],global:G[k],best,D:D.slice(0,8),G:G.slice(0,8)});
}
