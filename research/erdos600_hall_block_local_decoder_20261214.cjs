// Two triangle blocks, exact rational regression of the one-scalar relay.
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const q=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}const g=gcd(a,b);return [a/g,b/g]};
const A=([a,b],[c,d])=>q(a*d+c*b,b*d), M=([a,b],[c,d])=>q(a*c,b*d), D=([a,b],[c,d])=>q(a*d,b*c), N=([a,b])=>[-a,b], abs=x=>x[0]<0n?N(x):x, lt=([a,b],[c,d])=>a*d<c*b;
const Z=q(0),U=q(1);
function trees(edges,n,fn){
 for(let W=1;W<(1<<n);W++){
  const vs=[];for(let i=0;i<n;i++)if(W>>i&1)vs.push(i);
  for(let S=0;S<(1<<edges.length);S++){
   const es=edges.filter((_,j)=>S>>j&1);
   if(es.length!==vs.length-1||es.some(([u,v])=>!(W>>u&1)||!(W>>v&1)))continue;
   const x=Array(n).fill(null);x[vs[0]]=U;
   for(let i=0;i<n;i++)for(const [u,v,a,b] of es){
    if(x[u]&&!x[v])x[v]=M(x[u],N(D(a,b)));else if(!x[u]&&x[v])x[u]=M(x[v],N(D(b,a)));
   }
   if(vs.every(v=>x[v]))fn(x.map(y=>y??Z));
  }
 }
}
function cost(edges,x,unary){
 let f=Z;for(const [u,v,a,b] of edges)f=A(f,abs(A(M(a,x[u]),M(b,x[v]))));
 for(let i=0;i<x.length;i++)f=A(f,M(unary[i],abs(x[i])));return f;
}
function block(es,anchor,unary,kind){
 let best=kind===1?null:Z;
 trees(es,3,x=>{
  if(kind===0&&x[anchor][0]!==0n)return;
  if(kind===1){if(x[anchor][0]===0n)return;const v=x[anchor];x=x.map(u=>D(u,v));}
  const f=cost(es,x,unary);if(best===null||lt(f,best))best=f;
 });return best;
}
let seed=97;const rnd=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)%n);
const v=[[0,1],[1,2],[0,2],[2,3],[3,4],[2,4]];
let checked=0, eq=0;
for(let j=0;j<100;j++){
 const e=v.map(([a,b])=>[a,b,q(1+rnd(9)),q(1+rnd(9))]), w=v.slice(0,5).map(()=>q(rnd(6)));
 let opt=null;trees(e,5,x=>{
  const norm=x.map(abs).reduce(A,Z), val=D(cost(e,x,w),norm);
  if(opt===null||lt(val,opt))opt=val;
 });
 const L=e.slice(0,3),R=e.slice(3).map(([a,b,c,d])=>[a-2,b-2,c,d]);
 for(const lambda of [A(opt,q(-1,31)),opt,A(opt,q(1,31)),q(rnd(22),2)]){
  const u=w.map(x=>A(x,N(lambda)));
  const right=[Z,u[3],u[4]], flag=lt(block(R,0,right,0),Z);
  const verdict=flag||lt(block(L,0,[u[0],u[1],A(u[2],block(R,0,right,1))],-1),Z);
  if(verdict!==lt(opt,lambda))throw Error('threshold mismatch');
  checked++;if(!lt(lambda,opt)&&!lt(opt,lambda))eq++;
 }
}
console.log({checked,atExactOptimum:eq});
