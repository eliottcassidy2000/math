// Run with node. Check exact provenance and both rib-exit tolls.
let s=73; const rnd=m=>{s=(Math.imul(s,1664525)+1013904223)>>>0;return s%m;};
let endpoints=0, exits=0;
for(let trial=0;trial<2400;trial++){
 const n=3+rnd(16), a=1+rnd(n-2), b=a+rnd(n-a-1);
 const x=Array.from({length:n},(_,j)=>a<=j&&j<=b?17*rnd(6):4+rnd(10));
 let R=[x], P=[x.map((h,j)=>Array.from({length:n},(_,k)=>j===k?h:-Infinity))];
 // Independent backwards enumeration for a small sample of endpoints.
 function literal(t,i,k){
  if(!t)return i===k?x[i]:-Infinity;
  return Math.max(literal(t-1,i,k)-R[t-1][i+1],literal(t-1,i+1,k)-R[t-1][i]);
 }
 for(let t=0;t+1<n;t++){
  const row=R[t], p=P[t];
  if(t<=b-a){
   const c=b-t;
   if(Math.min(row[a-1],row[c+1])<4)throw Error("rib");
   for(const [child,other] of [[a-1,a-1],[c,c+1]]) {
    if(other===a-1 ? child!==a-1 : child!==c)throw Error("index");
    if(row[other]<4)throw Error("exit");
    exits++;
   }
  }
  R.push(row.slice(1).map((h,i)=>Math.abs(row[i]-h)));
  P.push(p.slice(1).map((v,i)=>v.map((z,k)=>Math.max(p[i][k]-row[i+1],z-row[i]))));
  for(let i=0;i<R[t+1].length;i++){
   if(Math.max(...P[t+1][i])!==R[t+1][i])throw Error("provenance");
   if(t+1>b-a)for(let k=a;k<=b;k++)if(P[t+1][i][k]>x[k]-4)throw Error("toll");
   if(trial<12&&t<7)for(let k=0;k<n;k++)if(P[t+1][i][k]!==literal(t+1,i,k))throw Error("enumeration");
   endpoints++;
  }
 }
}
console.log({endpoints,exits});
