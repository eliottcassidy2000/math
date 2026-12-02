function perms(n){const a=[];function f(p,left){if(!left){a.push(p);return;}for(let i=0;i<n;i++)if(left>>i&1)f([...p,i],left^(1<<i));}f([],2**n-1);return a;}
function check(ok){if(!ok)throw Error("check");}
const n=5,P=perms(n), classed=[];
const ij=Array.from({length:n},()=>Array(n).fill(-1));let count=0;
for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){ij[i][j]=ij[j][i]=count++;}
for(let m=0;m<2**count;m++){const set=new Set();for(let i=0;i<P.length;i++)if(P[i].every((x,j,p)=>j===0||Boolean(m>>ij[p[j-1]][x]&1)===(p[j-1]<x)))set.add(i);classed.push(set);}
let best=null;
for(let m=0;m<2**count;m++)for(let b=0;b<count;b++){
  const k=m^(1<<b);if(k<=m)continue;
  const a=classed[m],z=classed[k];if(a.size!==z.size)continue;
  const lost=[...a].filter(x=>!z.has(x));
  if(!best||lost.length>best.lost.length)best={m,k,b,H:a.size,lost,gain:[...z].filter(x=>!a.has(x))};
}
console.log({...best,lost:best.lost.map(i=>P[i]),gain:best.gain.map(i=>P[i])});
function collisions(G){
 let rt=0,coll=0,t=0,c=0,N=G.length,d=G[0].reduce((a,b)=>a+b);
 for(let i=0;i<N;i++)for(let j=0;j<N;j++)if(i!==j){let m=G[i][j]+G[i].reduce((s,v,k)=>s+v*G[k][j],0);rt+=m;coll+=m*(m-1);if(i<j){let s=m-G[i][j];c+=s*(s-1)/2;if(G[i][j])t+=s;}}
 check(c%2===0&&t%3===0);check(coll===12*t/3+8*c/2);check(rt===N*d*d);return [rt,coll,t/3,c/2];
}
const graphs=[[5,(i,j)=>Math.min(Math.abs(i-j),5-Math.abs(i-j))===1],[10,(i,j)=>Math.min(Math.abs(i-j),10-Math.abs(i-j))===1||Math.abs(i-j)===5]];
for(const [m,adj] of graphs)console.log(collisions(Array.from({length:m},(_,i)=>Array.from({length:m},(_,j)=>+adj(i,j)))));
