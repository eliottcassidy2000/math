# The size-31 page (13,18,31) is capped at 648

The [size-31 isolation theorem](https://github.com/eliottcassidy2000/math/blob/3b50eac3f67e86b7b14bb6e8a4232fc13f6c0d44/research/erdos600-order62-size31-isolated-page-reduction.md) left three pages. Here (13,18,31) is excluded by simultaneous nonnegative prices on separate histogram constraints; (14,17,31) and (15,16,31) are not resolved by this note.

The existing screen leaves 2,006 relaxed references and the joint k,l overlap test reduces these to 16. Use the same exact candidate types for each reference. On any fixed board column, with h holes and d reference edges, the counts n1,n2 of ordinary-head incidences of degrees one and two satisfy
```
max(0,a−h−d) ≤ n1+2n2 ≤ 2(a−h)−d,    n1+n2≤c−1.
```
The lower bound is mandatory coverage of every board edge; the upper is the book bound. A degree-s column incidence can only have link width u≤h+s. For nondecreasing scores f1,f2 its maximum local score is bounded by n1 f1(h+1)+n2 f2(h+2). Maximize over the two count variables and then over the hole histogram with exactly H holes. As the link type specifies 2v−e degree-one columns and e−v degree-two columns, the corresponding actual type charge is (2v−e)f1(u)+(e−v)f2(u). Transpose to price rows too. This carries the integral coverage requirement through the same comparison register as the upper uses, rather than adding a separate density assumption.

All these budgets are valid simultaneously. Let Q=100000; a numerical simplex only suggests nonnegative integer prices y_j measured in units 1/Q. For each possible ordinary type i with raw edge contribution s_i and budget weights w_ji, take the *exact* residual price
```
m=max(0,max_i(Q*s_i − sum_j y_j*w_ji)).
```
Then for budget caps B_j total edges are at most x+U+V+floor(((c−1)m+sum_j y_j B_j)/Q). Every term is an integer small enough for exact JavaScript arithmetic. The verifier asserts this is at most 648 for all 16 references; floating-point simplex accuracy is not a proof input. If a pivot fails it returns no certificate.

## Replay

Take the size-32 verifier's definitions up to (but not including) `const T=oneThreshold.toString();`. Append:
```js
function shist(a,b,c,H,U,V,E,f,g){
 let A=Array(H+1).fill(-1e9);A[0]=0;
 for(let s=0;s<b;s++){
  const d=s<2*V-E?1:s<V?2:0;
  const lo=d?U-d:0,hi=a-d,B=A.map(()=>-1e9);
  for(let h=lo;h<=hi&&h<=H;h++){
   const M=2*(a-h)-d,m=Math.max(0,a-h-d),F=f(h+1),G=g(h+2);
   let gain=-1e9;
   for(let k=0;k<=Math.min(c-1,Math.floor(M/2));k++){
    const l=Math.max(0,m-2*k),u=Math.min(c-1-k,M-2*k);
    if(l<=u)gain=Math.max(gain,k*G+(F>=0?u:l)*F);
   }
   if(gain<-1e8)continue;
   for(let j=0;j+h<=H;j++)if(A[j]>-1e8)B[j+h]=Math.max(B[j+h],A[j]+gain);
  }A=B;
 }return A[H];
}
function simplex(weights,B,S){
 // Bland-like deterministic pivot; returned floating dual is only a suggestion.
 let m=B.length,n=S.length,D=Array.from({length:m+1},()=>new Float64Array(n+1));
 let I=Array.from({length:m},(_,i)=>n+i),J=Array.from({length:n},(_,i)=>i);
 for(let i=0;i<m;i++){D[i].set(weights[i]);D[i][n]=B[i];}
 for(let j=0;j<n;j++)D[m][j]=-S[j];
 for(let it=0;it<10000;it++){
  let j=-1;for(let k=0;k<n;k++)if(D[m][k]<-1e-9&&(j<0||D[m][k]<D[m][j]-1e-9||Math.abs(D[m][k]-D[m][j])<=1e-9&&J[k]<J[j]))j=k;
  if(j<0){let y=new Float64Array(m);for(let k=0;k<n;k++)if(J[k]>=n)y[J[k]-n]=D[m][k];return y;}
  let i=-1;for(let k=0;k<m;k++)if(D[k][j]>1e-9){
   const r=D[k][n]/D[k][j],q=i<0?Infinity:D[i][n]/D[i][j];
   if(r<q-1e-9||Math.abs(r-q)<=1e-9&&I[k]<I[i])i=k;
  }
  if(i<0)return null;
  let v=1/D[i][j];
  for(let r=0;r<=m;r++)if(r!==i&&Math.abs(D[r][j])>1e-13){
   let t=D[r][j]*v;
   for(let k=0;k<=n;k++)if(k!==j)D[r][k]-=D[i][k]*t;
   D[r][j]=-t;
  }
  for(let k=0;k<=n;k++)if(k!==j)D[i][k]*=v;
  D[i][j]=v;[I[i],J[j]]=[J[j],I[i]];
 }return null;
}
function LP(w){
 const [a,b,c,x,U,V,E,J]=w,H=a*b-x,T=dual(w,648,true),K=c-1;
 const D=[[K,T.map(()=>1),"count"],[2*x-E,T.map(k=>k[2]),"edges"],[E,T.map(k=>k[3]),"repeat"]];
 for(const swap of [0,1]){
  const A=swap?[b,a,c,H,V,U,E]:[a,b,c,H,U,V,E];
  const F=[[],[5],[6],[7],[8],[9],[5,7],[6,8],[7,9],[5,7,9],[7,8,9],[8,9,10]];
  for(const L of F.slice(1)){
   let f=n=>L.filter(t=>n>=t).length;
   D.push([hist(...A,f),T.map(([u,v])=>swap?f(v)*u:f(u)*v),[swap,L]]);
  }
  for(let l=4;l<=10;l++)for(let mode of [1,2,3])for(let sn of [0,1]){
   let f=n=>(sn?1:0)+(mode&1?Number(n>=l):0),g=n=>(sn?2:0)+(mode&2?Number(n>=l):0);
   // If signed (sn=1), shift by degree and subtract the threshold indicator from the narrow types.
   if(sn){f=n=>1-(mode&1?Number(n<l):0);g=n=>2-(mode&2?Number(n<l):0);}
   const B=shist(...A,f,g);if(B<0)return [0,[]];
   D.push([B,T.map(([u,v,e])=>{if(swap)[u,v]=[v,u];return (2*v-e)*f(u)+(e-v)*g(u);}),[swap,l,mode,sn]]);
  }
 }
 const S=T.map(([u,v])=>u+v);
 let y=simplex(D.map(x=>x[1]),D.map(x=>x[0]),S);if(!y)return [1e9,[]];
 const q=100000;
 let Y=Array.from(y,yi=>Math.max(0,Math.round(q*yi)));Y[0]=0;
 let net=Math.max(0,...S.map((s,i)=>q*s-D.reduce((j,[B,X],k)=>j+Y[k]*X[i],0)));
 let z=Y.reduce((s,v,k)=>s+v*D[k][0],K*net);
 return [x+U+V+Math.floor(z/q),Y.map((v,i)=>[D[i][2],v]).filter(([,v])=>v),[z,q,net],T.map((t,i)=>[t,q*S[i]-D.reduce((j,[B,X],k)=>j+Y[k]*X[i],0)]).filter(([t,v])=>v>=net-Math.max(0,z-q*(649-x-U-V)))];
}

const S=oneThreshold.toString();
const F=Array.from({length:7},(_,i)=>{let t=i+2;return Function("upperHull","return "+S.replace("h<3","h<"+(t-2)).replace("h===3","h==="+(t-2)).replace("u>=5","u>="+t))(upperHull);});
records.length=0;anchored(13,18,31,648);
const K=records.filter(w=>{const [a,b,c,x,U,V,E,J]=w;return F.every(fn=>fn(w)>648&&fn([b,a,c,x,V,U,E,J])>648);});
const R=K.filter(w=>dual(w)[0]>648);
if(K.length!==2006||R.length!==16||R.some(w=>LP(w)[0]>648))throw Error("13x18 screen");
output([K.length,R.length,0]);

```
