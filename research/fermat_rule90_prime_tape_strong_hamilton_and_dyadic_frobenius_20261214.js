// Run with Node.js; exact integer checks, no dependencies.
const check=(ok,msg)=>{if(!ok)throw Error(msg);};
function K4(strong){
 const a=Array.from({length:4},()=>Array(4).fill(0));
 const arcs=strong?[[0,1],[1,2],[2,3],[3,0],[0,2],[1,3]]:[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
 for(const [i,j] of arcs)a[i][j]=1;
 return a;
}
function counts(a){
 const n=a.length,N=1<<n,f=Array.from({length:N},()=>Array(n).fill(0n));
 for(let i=0;i<n;i++)f[1<<i][i]=1n;
 for(let m=1;m<N;m++)for(let i=0;i<n;i++)if(f[m][i])
   for(let j=0;j<n;j++)if(!(m>>j&1)&&a[i][j])f[m|1<<j][j]+=f[m][i];
 const H=f.map(v=>v.reduce((s,x)=>s+x,0n));H[0]=1n;
 return [H.at(-1),H.reduce((z,h,i)=>z+h*H[(N-1)^i],0n)];
}
function wrap(blocks){
 const b=blocks.reduce((s,x)=>s+x.length,0),n=b+2;
 const a=Array.from({length:n},()=>Array(n).fill(0));let k=0;
 for(const z of blocks){
   for(let i=0;i<z.length;i++){
      for(let j=0;j<z.length;j++)a[k+i][k+j]=z[i][j];
      for(let j=k+z.length;j<b;j++)a[k+i][j]=1;
   }k+=z.length;
 }
 for(let i=0;i<b;i++){a[i][b]=1;a[b+1][i]=1;}a[b][b+1]=1;
 return a;
}
check(counts(K4(false)).join()==="1,16","transitive K4");
check(counts(K4(true)).join()==="5,32","strong K4");
check(counts(wrap([K4(true),[[0]],[[0]]]))[0]===133n,"7*19");
check(counts(wrap([K4(true),K4(false)]))[0]===517n,"two blocks");
let cyc=0;
for(const N of [1,2,3,4,5,7,8,12,16,17,32])for(const d of [2,4,8,32,256]){
 const poly=Array(N).fill(0n);let C=1n;
 for(let j=0;j<=d;j++){poly[j%N]+=C;if(j<d)C=C*BigInt(d-j)/BigInt(j+1);}
 poly[0]--;poly[d%N]--;
 check(!poly.some((x,j)=>x%2n||((x/2n)&1n)!==(j===(d/2)%N?1n:0n)),"cyclic defect");cyc++;
}
const n=16384,P=new Uint8Array(200001),p=[];
for(let x=2;x*x<P.length;x++)if(!P[x])for(let y=x*x;y<P.length;y+=x)P[y]=1;
for(let x=3;x<P.length&&p.length<=n;x+=2)if(!P[x])p.push(x);
const g=p.slice(1).map((x,i)=>((x-p[i])/2)&1);
const primeDefects=g.slice(2048,14336).reduce((s,x)=>s+x,0);
check(primeDefects===7200&&p[n]===180533,"prime tape count");
console.log({cyclicChecks:cyc,primeDefects,validWindows:n-4096,lastPrime:p[n]});
