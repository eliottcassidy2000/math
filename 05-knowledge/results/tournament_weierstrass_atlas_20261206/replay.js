const mul=(a,b)=>[a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]],add=(a,b)=>[a[0]+b[0],a[1]+b[1]];
function flag(A,r,I){const y=I.map(i=>A[i][r]),d=I.map((i,k)=>y[k]+I.reduce((a,j)=>a+A[i][j],0)),D=d.reduce((a,b)=>a+b),Y=y.reduce((a,b)=>a+b),z=d.map((v,i)=>[12*v-4*D,12*y[i]-4*Y-3*v+D]);const p=add(add(mul(z[0],z[1]),mul(z[0],z[2])),mul(z[1],z[2])),q=mul(mul(z[0],z[1]),z[2]).map(x=>-x);return [...p,...q,Y].join(',');}
function ham(A){let n=A.length,F=(1<<n)-1,D=new Int32Array((F+1)*n);for(let i=0;i<n;i++)D[(1<<i)*n+i]=1;for(let u=1;u<F;u++)for(let i=0;i<n;i++)if(D[u*n+i])for(let j=0;j<n;j++)if(!(u>>j&1)&&A[i][j]>0)D[(u|1<<j)*n+j]+=D[u*n+i];return D.slice(F*n).reduce((a,b)=>a+b);}
function test(n,all){const E=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)E.push([i,j]);let flags=[];for(let r=all?0:n-1;r<n;r++)for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)for(let k=j+1;k<n;k++)if(![i,j,k].includes(r))flags.push([r,[i,j,k]]);const M=new Map();for(let w=0;w<1<<E.length;w++){let A=Array.from({length:n},()=>Array(n).fill(0));E.forEach(([a,b],i)=>{A[a][b]=(w>>i&1)?1:-1;A[b][a]=-A[a][b];});let tags=flags.map(([r,i])=>flag(A,r,i)).sort().join(';'),H=ham(A);if(M.has(tags)){const [K,W,B]=M.get(tags);if(K!==H)return {n,all,H,K,w,W,rows:[A,B].map(U=>U.map(row=>row.reduce((a,b,i)=>a+(b>0?1<<i:0),0))),tags};}else M.set(tags,[H,w,A]);}return {n,all,size:M.size};}
const ok=(x,m)=>{if(!x)throw Error(m)};
const from=R=>R.map((r,i)=>R.map((_,j)=>i===j?0:r>>j&1?1:-1));
const perm=a=>!a.length?[[]]:a.flatMap((x,i)=>perm(a.filter((_,j)=>i!==j)).map(p=>[x,...p]));
const types=new Map();
for(let w=0;w<64;w++){
  let A=Array.from({length:4},()=>Array(4).fill(0)),b=0;
  for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){A[i][j]=w>>b++&1?1:-1;A[j][i]=-A[i][j];}
  const key=perm([0,1,2]).map(p=>[...p,3].flatMap(i=>[...p,3].map(j=>A[i][j])).join(',')).sort()[0];
  const f=flag(A,3,[0,1,2]);if(types.has(key))ok(types.get(key)[0]===f,"relabeling");else types.set(key,[f,ham(A)]);
}
ok(types.size===12,"rooted classes");
const f=new Set(),delta=new Set(),shapes=new Map();
const scale=(z,k)=>z.map(x=>x*k),gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
for(const [obs,H] of types.values()){
 const b=obs.split(',').map(BigInt),p=b.slice(0,2),q=b.slice(2,4),t=scale(mul(mul(p,p),p),4n),d=add(t,scale(mul(q,q),27n));
 f.add(b.slice(0,4).join(','));delta.add(obs);
 let j;
 if(d.every(v=>v===0n)){j=b.slice(0,4).every(v=>v===0n)?"cusp":"node";}
 else {const N=scale(mul(t,[d[0],-d[1]]),1728n),D=d[0]*d[0]+d[1]*d[1],g=gcd(gcd(N[0],N[1]),D);j=[N[0]/g,N[1]/g,D/g].join(',');}
 const pair=shapes.get(j)??[0,H];ok(pair[1]===H,"shape keeps H");pair[0]++;shapes.set(j,pair);
}
ok(f.size===10&&delta.size===12&&shapes.size===6&&[...shapes.values()].every(p=>p[0]===2),"atlas counts");
const all=A=>A.flatMap((_,r)=>A.flatMap((_,i)=>A.flatMap((_,j)=>A.flatMap((_,k)=>
 i<j&&j<k&&![i,j,k].includes(r)?[flag(A,r,[i,j,k])]:[])))).sort().join(';');
const x=from([18,8,3,5,14]),y=from([16,9,3,5,14]);
ok(all(x)===all(y)&&ham(x)===13&&ham(y)===15,"five-vertex pair");
const cycles=(A,k)=>perm([...A.keys()]).filter(p=>p.slice(k).every((x,i,a)=>!i||a[i-1]<x)
 &&p[0]===Math.min(...p.slice(0,k))&&p.slice(0,k).every((x,i)=>A[x][p[(i+1)%k]]>0)).length;
ok(cycles(x,3)===4&&cycles(y,3)===4&&cycles(x,5)===2&&cycles(y,5)===3,"cycle census");
console.log(Object.fromEntries(shapes));console.log('PASS: twelve rooted classes and five-vertex overlap obstruction');
