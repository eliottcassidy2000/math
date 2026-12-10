// node replay.js
const assert=require("node:assert/strict");
const rows=[[3,31n,-11n,11n],[7,19531n,29n,11381n],
 [11,12207031n,6469n,5885186n],[13,305175781n,-8839n,185070259n]];
const mod=(x,p)=>(x%p+p)%p;
function per(M,p){
 const d=Array(1<<M.length).fill(0n);d[0]=1n;
 for(let s=0;s<d.length-1;s++){
  const i=s.toString(2).replaceAll("0","").length;
  for(let j=0;j<M.length;j++)if(!(s>>j&1)){
   const t=s|(1<<j);
   d[t]=mod(d[t]+d[s]*M[i][j],p);
  }
 }
 return d.at(-1);
}
for(const [f,p,wantX,want] of rows){
 for(let d=2n;d*d<=p;d++)assert.notEqual(p%d,0n);
 assert.equal(5n**BigInt(f),4n*p+1n);
 let x=1n,y=0n;
 for(let k=0;k<f;k++)[x,y]=[x-2n*y,y+2n*x];
 assert.equal(x,wantX);assert.equal(x*x+y*y,4n*p+1n);
 assert.equal(mod(x-(2n*p-1n),8n),0n);
 const P=27n*x**8n+24n*x**6n-120n*x**5n+262n*x**4n-48n*x**3n-64n*x*x-24n*x+71n;
 const V=[[x-1n,-1n-x,y,-y],[-1n-x,x-1n,-y,y],
          [y,-y,1n-x,1n+x],[-y,y,1n+x,1n-x]];
 const A=[[1n,1n],[1n,-1n]],K=[[1n,-1n],[-1n,-1n]];
 const M=Array.from({length:8},(_,i)=>Array.from({length:8},(_,j)=>
  V[i>>1][j>>1]*A[i&1][j&1]+((i>>1)===(j>>1)?2n*K[i&1][j&1]:0n)));
 assert.equal(mod(4n*P,p),want);assert.equal(per(M,p),mod(32n*want,p));
 console.log({f,conference:String(4n*p+2n),hadamard:String(8n*p+4n),x:String(x),y:String(y),residue:String(want)});
}
