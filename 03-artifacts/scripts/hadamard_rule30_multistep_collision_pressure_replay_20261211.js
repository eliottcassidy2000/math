function Cmat(k){const N=1<<(k-1);
 const M=[0,1,2].map(t=>Array.from({length:N},(_,x)=>Array.from({length:N},(_,y)=>{
   const v=j=>j===0?+(t===2):x>>(j-1)&1,z=j=>y>>(j-1)&1;
   if((v(0)|v(1))!==+(t!==0))return 0n;
   for(let j=1;j<=k-2;j++)if((v(j-1)^z(j))!==(v(j)|v(j+1)))return 0n;
   return BigInt(v(k-1)<=(v(k-2)^z(k-1)));
 })));
 return Array.from({length:N*N},(_,i)=>Array.from({length:N*N},(_,j)=>M.reduce((s,m)=>s+m[Math.floor(i/N)][Math.floor(j/N)]*m[i%N][j%N],0n)));
}
function tracechar(A){const N=A.length,P=A.map((r,i)=>r.map((_,j)=>+(i===j)?1n:0n)),nz=A.map(r=>r.flatMap((x,j)=>x?[[j,x]]:[]));
 let Q=P;const tr=[BigInt(N)],p=[1n];
 for(let n=1;n<=N;n++){
  Q=nz.map(r=>{const z=Array(N).fill(0n);for(const [j,x] of r)for(let l=0;l<N;l++)z[l]+=Q[j][l]*x;return z;});
  tr.push(Q.reduce((s,r,i)=>s+r[i],0n));
  const x=-p.reduce((s,y,i)=>s+y*tr[n-i],0n);
  if(x%BigInt(n))throw Error('newton');p[n]=x/BigInt(n);
 }
 return [tr,p];
}
function factors(p){let a=p.slice();const factors=[];
 for(let n=-30;n<=30;n++){
 let m=0;while(a.length>1){const x=BigInt(n),b=[a[0]];
 for(let i=1;i<a.length;i++)b[i]=a[i]+b[i-1]*x;
 if(b.pop())break;m++;a=b;}if(m)factors.push([n,m]);}
 return {factors,p:a};
}
function strong(A){
 const N=A.length,B=A.map((r,i)=>r.reduce((m,y,j)=>(y||i===j)?m|(1n<<BigInt(j)):m,0n));
 for(let t=0;t<N;t++)for(let i=0;i<N;i++)if(B[i]>>BigInt(t)&1n)B[i]|=B[t];
 const C=[];for(let i=0;i<N;i++)if(!C.some(g=>g.includes(i)))C.push(B.flatMap((m,j)=>(B[i]>>BigInt(j)&1n)&&(m>>BigInt(i)&1n)?[j]:[]));
 return C;
}
function split(A,N){
 const pairs=mode=>Array.from({length:N},(_,i)=>[...Array(N).keys()].filter(j=>j>i||mode===1&&j===i).map(j=>[i,j])).flat();
 return [1,-1].map(mode=>pairs(mode).map(([i,j])=>pairs(mode).map(([u,v])=>A[N*i+j][N*u+v]+(u===v?0n:BigInt(mode)*A[N*i+j][N*v+u]))));
}
const Aa=[2,3,4].map(Cmat);
for(let t=0;t<3;t++){
 const A=Aa[t],k=t+2,S=strong(A).sort((a,b)=>b.length-a.length);
 const sig=S.map(s=>[s.length,s.reduce((v,i)=>v+Number(A[i][i]),0)]);
 const expected=[[[4,3]],[[16,3]],[[62,3],[1,0],[1,0]]][t];
 if(JSON.stringify(sig)!==JSON.stringify(expected))throw Error('SCC');
 const B=S[0].map(i=>S[0].map(j=>A[i][j]));let v=B.map(()=>1n);
 const op=u=>B.map(r=>r.reduce((s,a,j)=>s+a*u[j],0n));
 for(let i=0;i<100;i++)v=op(v);
 const q=op(v),L=[3999999999n,4022864871n,4197320700n][t],D=1000000000n;
 for(let i=0;i<v.length;i++)if(!(L*v[i]<D*q[i]&&D*q[i]<(L+(t===0?2n:1n))*v[i]))throw Error('rate');
 if(t===1){
  const [U,V]=split(A,4);
  const Pu=tracechar(U)[1],Pv=tracechar(V)[1];
  const actual=JSON.stringify([factors(Pu),factors(Pv)],(_,x)=>typeof x==='bigint'?String(x):x);
  const wanted=JSON.stringify([{factors:[[0,3],[1,2]],p:["1","-4","-5","18","10","-12"]},{factors:[[-1,1],[0,1]],p:["1","2","-1","-2","2"]}]);
  if(actual!==wanted)throw Error(actual);
 }
 console.log(k,sig,String(L),String(L+(t===0?2n:1n)));
}
function phi(w){return w.map((t,i)=>{const s=+(t===2),d=+(t!==0),r=d^+(w[(i+1)%w.length]===2);return r?2:s;});}
let tests=0;
for(let n=1;n<=9;n++){
 const W=Array.from({length:3**n},(_,j)=>Array.from(j.toString(3).padStart(n,'0'),Number));
 let image=W;
 for(let t=0;t<3;t++){
  image=image.map(phi);
  const fibers=new Uint32Array(W.length);
  for(const w of image)fibers[parseInt(w.join(''),3)]++;
  let C=0n;for(const f of fibers)C+=BigInt(f)*BigInt(f);
  if(C!==tracechar(Aa[t])[0][n]&&n<=Aa[t].length)throw Error([n,t,C]);
  // For all n, compute the trace independently by straightforward powers.
  const A=Aa[t],N=A.length,nz=A.map(r=>r.flatMap((x,j)=>x?[[j,x]]:[]));
  let Q=A.map((r,i)=>r.map((_,j)=>i===j?1n:0n));
  for(let k=0;k<n;k++)Q=nz.map(r=>{const z=Array(N).fill(0n);for(const [j,x] of r)for(let l=0;l<N;l++)z[l]+=Q[j][l]*x;return z;});
  if(Q.reduce((s,r,i)=>s+r[i],0n)!==C)throw Error('collision');
  tests+=W.length;
 }
}
console.log(tests);
