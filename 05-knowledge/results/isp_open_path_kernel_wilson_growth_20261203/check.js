const assert=require("node:assert/strict");
const poly=n=>new Int32Array(1<<n);
function addProd(out,a,b,join=0,coef=1){
 for(let i=0;i<a.length;i++)if(a[i]&&!(i&join))
 for(let j=0;j<b.length;j++)if(b[j]&&!(j&(i|join)))out[i|j|join]+=coef*a[i]*b[j];
}
function path(A){
 const n=A.length,R=A.map(()=>A.map(()=>poly(n)));
 for(let i=0;i<n;i++)R[i][i][1<<i]=1;
 for(let s=1;s<1<<n;s++)
 for(let u=0;u<n;u++)for(let v=0;v<n;v++)if(R[u][v][s])
   for(let w=0;w<n;w++)if(A[v][w]&&!(s>>w&1))R[u][w][s|1<<w]+=R[u][v][s];
 return R;
}
function cycles(A,R){
 const n=A.length,C=poly(n);
 for(let s=1;s<1<<n;s++){
   let j=0;while(!(s>>j&1))j++;
   for(let v=0;v<n;v++)if(A[v][j])C[s]+=R[j][v][s];
 }
 return C;
}
function maskGraph(n,m){
 const A=Array.from({length:n},()=>Array(n).fill(0));let b=0;
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++){A[i][j]=(m>>b++)&1;A[j][i]=1-A[i][j];}
 return A;
}
function verify(n,m){
 const A=maskGraph(n,m),N=n-1,old=A.slice(0,N).map(r=>r.slice(0,N)),R=path(old),P=path(A),C=cycles(A,P);
 const left=old.map(()=>poly(N)),right=old.map(()=>poly(N)),closed=poly(N);
 for(let i=0;i<N;i++)for(let j=0;j<N;j++)for(let v=0;v<1<<N;v++){
   left[i][v]+=R[i][j][v]*A[j][N];
   right[j][v]+=A[N][i]*R[i][j][v];
   closed[v]+=A[N][i]*R[i][j][v]*A[j][N];
 }
 for(let v=0;v<1<<N;v++)assert.equal(C[v|1<<N],closed[v]);
 for(let i=0;i<N;i++)for(let j=0;j<N;j++){
   const newKernel=poly(n);newKernel.set(R[i][j]);addProd(newKernel,left[i],right[j],1<<N);
   assert.deepEqual(newKernel,P[i][j]);
 }
 for(let i=0;i<N;i++)for(let v=0;v<1<<N;v++){
   assert.equal(P[i][N][v|1<<N],left[i][v]);assert.equal(P[N][i][v|1<<N],right[i][v]);
 }
 // Double insertion: all cycles using the two marked vertices.
 const V=n-2,W=n-1,H=A.slice(0,V).map(r=>r.slice(0,V)),K=path(H);
 function effective(i,j){
  const p=poly(V);p[0]=A[i][j];
  for(let a=0;a<V;a++)for(let b=0;b<V;b++)if(A[i][a]&&A[b][j])
   for(let s=1;s<1<<V;s++)p[s]+=K[a][b][s];
  return p;
 }
 const test=poly(n),mark=(1<<V)|(1<<W);
 addProd(test,effective(V,W),effective(W,V),mark);
 for(let v=0;v<1<<V;v++)assert.equal(C[v|mark],test[v|mark]);
}
for(let n=3;n<=5;n++)for(let m=0;m<2**(n*(n-1)/2);m++)verify(n,m);
console.log("Exact path, one-site and two-site cycle recursions verified on all 1096 tournaments of orders 3–5");
