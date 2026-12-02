"use strict";
const assert=(x,m)=>{if(!x)throw Error(m);};
const mat=(r,c)=>Array.from({length:r},()=>Array(c).fill(0));
function graph(n,edges){const A=mat(n,n);for(const [i,j] of edges)A[i][j]=A[j][i]=1;return A;}
const range=n=>Array.from({length:n},(_,i)=>i);
function petersen(){
 const S=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)S.push((1<<i)|(1<<j));
 return graph(10,S.flatMap((x,i)=>S.flatMap((y,j)=>i<j&&!(x&y)?[[i,j]]:[])));
}
function hs(){
 const E=[];
 for(let i=0;i<5;i++)for(let x=0;x<5;x++){
   E.push([5*i+x,5*i+(x+1)%5],[25+5*i+x,25+5*i+(x+2)%5]);
   for(let j=0;j<5;j++)E.push([5*i+x,25+5*j+(x+i*j)%5]);
 }
 return graph(50,E);
}
function rooted(A){
 const d=A[0].reduce((a,b)=>a+b),n=A.length,ids=range(n);
 assert(n===d*d+1,"Moore order");
 for(let i=0;i<n;i++)for(let j=0;j<n;j++)assert(ids.reduce((z,k)=>z+A[i][k]*A[k][j],A[i][j])===(i===j?d:1),"Moore graph identity");
 const root=0,heads=ids.filter(i=>A[root][i]);
 const F=heads.map(h=>ids.filter(j=>j!==root&&A[h][j]));
 const B=F.flat().map(i=>F.flat().map(j=>A[i][j]));
 return [d,B];
}
function profile(d,B,b,verify=true){
 const m=d-1,k=m/b,n=B.length,l=d*b;
 const addr=i=>Math.floor(i/k),M=mat(l,l),T=mat(n,l);
 for(let x=0;x<n;x++)for(let y=0;y<n;y++)if(B[x][y]){
   T[x][addr(y)]++;M[addr(x)][addr(y)]++;
 }
 const R=mat(l,l);
 for(let i=0;i<l;i++)for(let j=0;j<l;j++){
   const e=k*k*m*(i===j)+k*k*k*(Math.floor(i/b)!==Math.floor(j/b));
   R[i][j]=e-k*M[i][j]-range(l).reduce((z,g)=>z+M[i][g]*M[g][j],0);
   if(verify)assert(R[i][j]===k*T.reduce((z,t)=>z+t[i]*t[j],0)-range(l).reduce((z,g)=>z+M[i][g]*M[g][j],0),"Gram");
 }
 const tr=R.reduce((s,r,i)=>s+r[i],0),res=R.flatMap((r,i)=>r.flatMap((x,j)=>i<j&&x*x>R[i][i]*R[j][j]?[[i,j]]:[])).length;
 const rho=(d===3?3:5),a=(d===3?2:3),rem=d*(b-1)*a%rho;
 let misses=0;
 function best(N,used=0,i=0){
   if(i===b)return 0;
   return Math.max(...range(b).filter(j=>!(used>>j&1)).map(j=>N[i][j]+best(N,used|1<<j,i+1)));
 }
 for(let i=0;i<d;i++)for(let j=i+1;j<d;j++)misses+=m-best(range(b).map(a=>range(b).map(c=>M[i*b+a][j*b+c])));
 if(verify){
   assert(!res&&tr>=k*k*rem*(rho-rem),"spectral defect");
   assert(tr<=4*(k-1)*misses,"contact cost");
 }
 return {d,b,k,tr,misses,res};
}
const [d1,B1]=rooted(petersen()),[d2,B2]=rooted(hs());
const controls=[profile(d1,B1,2),profile(d2,B2,2),profile(d2,B2,3)];
const B=B2.map(r=>r.slice()), p=B[0].findIndex((v,i)=>i>=6&&i<12&&v),q=B[1].findIndex((v,i)=>i>=6&&i<12&&v);
for(const [x,y,v] of [[0,p,0],[1,q,0],[0,q,1],[1,p,1]]) B[x][y]=B[y][x]=v;
const broken=[profile(d2,B,2,false),profile(d2,B,3,false)];
assert(JSON.stringify(broken)===JSON.stringify(controls.slice(1)),"same compression summary");
for(const b of [2,3]){
 const k=6/b;
 assert(Math.floor(p/k)===Math.floor(q/k)||Math.floor(0/k)===Math.floor(1/k),"entire block data unchanged");
}
let squares=0,triangles=0;
for(let i=0;i<B.length;i++)for(let j=i+1;j<B.length;j++){
 const c=B[i].reduce((s,v,k)=>s+v*B[j][k],0);
 triangles+=B[i][j]*c; squares+=c*(c-1)/2;
}
assert(triangles===6&&squares===16,"changed lifts");

function voltageBudget(k) {
 let best=Infinity, at=-1;
 for(let m=0;m<=1596;m++){
  const a=Math.floor(2*m/57),r=2*m%57,W=57*a*(a-1)/2+r*a,B=1596-m;
  if(2*W+2*m>m*(56+k))continue;
  const T=Math.max(0,W-m*(k-1));
  if(T>55*B)continue;
  const lower=Math.max(B,T-k*B);
  if(lower<best){best=lower;at=m;}
 }
 return [best,at,Math.ceil(56*best/111)];
}
const budgets=[voltageBudget(7),voltageBudget(8)];
assert(JSON.stringify(budgets)==="[[1007,589,509],[971,625,490]]","voltage bounds");
assert(Math.ceil(7**2*36/24)===74&&Math.ceil(8**2*54/28)===124,"general bounds");
console.log(JSON.stringify({controls,broken,triangles:triangles/3,squares:squares/2,budgets}));
