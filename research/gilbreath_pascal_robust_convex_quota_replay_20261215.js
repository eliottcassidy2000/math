// node. Compare convex pairing with the quadratic Pascal quota update.
const INF=Infinity;
function fast(A,B,D,high){
 const C=[],choose=[];
 if(!high){
  let a=0,b=0;C.push(A[0]+B[0]);choose.push([0,0]);
  for(let k=1;k<=D;k++){
   let x=Number.isFinite(A[a+1])?A[a+1]-A[a]:INF,y=Number.isFinite(B[b+1])?B[b+1]-B[b]:INF;
   if(x===INF&&y===INF){C.push(INF);choose.push(null);continue;}
   if(x<=y)a++;else b++;
   C.push(A[a]+B[b]);choose.push([a,b]);
  }
  return [C,choose];
 }
 let z=-1,best=INF;
 for(let a=0;a<=D;a++)if(A[a]+B[D-a]<best){z=a;best=A[a]+B[D-a];}
 for(let k=0;k<=D;k++){
  if(2*k>=D){C.push(A[k]+B[k]);choose.push([k,k]);}
  else if(z<0){C.push(INF);choose.push(null);}
  else {let a=Math.max(k,Math.min(z,D-k));C.push(A[a]+B[D-a]);choose.push([a,D-a]);}
 }
 return [C,choose];
}
function slow(A,B,D,k,high){
 let z=INF;
 for(let a=0;a<=D;a++)for(let b=0;b<=D;b++)
 if(high?(a>=k&&b>=k&&a+b>=D):a+b>=k)z=Math.min(z,A[a]+B[b]);
 return z;
}
let seed=3941,checks=0;
const R=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>11)%n;
function leaf(D){let m=R(D+1),d=0,A=[0];for(let i=1;i<=D;i++){d+=R(9);A[i]=i<=m?A[i-1]+d:INF;}return A;}
for(let z=0;z<12000;z++){
 const D=1+R(21),N=2**(1+R(4));let r=1+R(N),w=Array.from({length:N},()=>leaf(D));
 while(w.length>1){let H=w.length/2,high=r>H,v=[];
  for(let i=0;i<H;i++){
   let A=w[i],B=w[i+H], [C,Q]=fast(A,B,D,high);
   for(let k=0;k<=D;k++){
     if(C[k]!==slow(A,B,D,k,high))throw Error("not optimal");
     if(Number.isFinite(C[k])){
       if(!Q[k]||A[Q[k][0]]+B[Q[k][1]]!==C[k])throw Error("witness");
       if(k>=2&&C[k]-C[k-1]<C[k-1]-C[k-2])throw Error("nonconvex");
     }
     checks++;
   }
   v.push(C);
  }
  if(high)r-=H;w=v;
 }
}
console.log({checks});
