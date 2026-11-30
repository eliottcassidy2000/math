const assert=require("node:assert/strict");
const a=20,s=1000,N=5*a+s,r=n=>Array.from({length:n},(_,i)=>i);
const E=[];for(let i=0;i<5;i++)for(let x=0;x<a;x++)for(let y=0;y<a;y++)if(x||y)E.push([i*a+x,((i+1)%5)*a+y]);
for(let v=5*a;v<N;v++)for(let i=0;i<5;i++)E.push([v,i*a]);
const adj=r(N).map(()=>new Set());for(const [u,v] of E){adj[u].add(v);adj[v].add(u);}
for(const [u,v] of E)assert(![...adj[u]].some(x=>adj[v].has(x)));
const type=v=>v<5*a?Math.floor(v/a):0;
const m=Math.min(...r(5).map(k=>E.filter(([u,v])=>((type(u)-k+5)%5%2)===((type(v)-k+5)%5%2)).length));
assert(m<=N*N/25);
const lim=1000000,f=Int32Array.from({length:lim+1},(_,i)=>i);
for(let p=2;p<=lim;p++)if(f[p]===p)for(let k=p;k<=lim;k+=p)f[k]-=f[k]/p;
for(let n=1;n<=lim;n++){
 const b=f[n], u=b/(b&-b);
 assert(n/b<=4*Math.exp(u/f[u]-1));
}
console.log({sampleUncut:m, threshold:N*N/25,checkedTotientPreimages:lim});
