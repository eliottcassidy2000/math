// node replay.js
const rows=[[1009,155,1003,-2570,10820],[1019,null,1013,null,null],
 [10009,1993,10003,2488,211634],[10007,null,10001,null,null]];
for(const [p,wantA,wantGood] of rows){
 const mod=x=>(x%p+p)%p;
 function power(a,k){let z=1;while(k){if(k&1)z=z*a%p;a=a*a%p;k>>=1;}return z}
 const squares=new Int32Array(p);
 for(let t=0;t<p;t++)squares[t*t%p]++;
 let a=-1;for(let x=0;x<p;x++)if(243*(x*x%p)%p===1){a=x;break}
 if(a<0||wantA!==null&&a!==wantA)throw Error("branch spacing");
 const rf=new Int8Array(p),rgAtSquare=new Int8Array(p);
 const inv6=power(6,p-2),inv972=power(972%p,p-2);
 for(let x=0;x<p;x++){
  const cube=(x*x%p)*x%p;
  rf[mod((cube-x)*inv6)]++;
  rgAtSquare[mod((20-cube+12*x)*inv972)]++;
 }
 const A=new Int8Array(p),D=new Int8Array(p),B=new Int8Array(p);
 const chi=x=>x===0?0:squares[x]?1:-1;
 const delta=chi(mod(-3));
 for(let t=0;t<p;t++){
  const q=t*t%p;A[t]=chi(mod(1-243*q));D[t]=chi(mod(1-27*q));
  B[t]=2*(rf[t]-1)+A[t]*(rgAtSquare[q]-1);
 }
 let good=0,pair=0,third=0;
 for(let t=0;t<p;t++){
  const u=mod(t-2*a),v=mod(t-4*a);
  if(A[t]*D[t]*A[u]*D[u]*A[v]*D[v]===0)continue;
  good++;
  const b1=delta*A[u]*D[u];
  if(A[t]*A[v]*b1!==delta)throw Error("resonance sign");
  const x=B[t]**2-5,y=B[u]**2-5,z=B[v]**2-5;
  pair+=x*y;third+=x*y*z;
 }
 if(good!==wantGood)throw Error("six branch points");
 console.log({p,a,good,delta,pair,third});
}
