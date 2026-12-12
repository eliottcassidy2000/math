// Exact rectangle variance and full defect centered-flux identity on Paley cores.
function dot(a,b){return a.reduce((s,x,j)=>s+x*b[j],0);}
let seed=13579;
const rand=n=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed%n;};
function perm(n){const p=Array.from({length:n},(_,j)=>j);for(let i=n-1;i>0;i--){const j=rand(i+1);[p[i],p[j]]=[p[j],p[i]];}return p;}
const V=[[1,1,1],[1,-1,-1],[-1,1,-1],[-1,-1,1]];
const D=[[0,-1,1,1],[1,0,-1,-1],[-1,1,0,-1],[-1,1,1,0]];
let rectangles=0,boards=0;
for(const n of [7,11,19,23,31]){
 const t=Array.from({length:n},(_,i)=>i),sq=new Set(t.slice(1).map(i=>i*i%n));
 const S=t.map(i=>t.map(j=>i===j?0:sq.has((j-i+n)%n)?1:-1));
 let sum=0,count=0;
 for(const a of t)for(const b of t)if(a!==b)for(const c of t)if(c!==a&&c!==b)for(const d of t)if(d!==a&&d!==b&&d!==c){
    sum+=(S[a][c]-S[b][c]-S[a][d]+S[b][d])**2;count++;
 }
 if(sum*(n-2)!==count*4*n)throw Error("rectangle");
 rectangles+=count;
 const k=2*Math.floor((n+2)/6), kk=[k,k,n-2*k];
 let constant=null;
 for(let rep=0;rep<128;rep++){
  const p=perm(n),X=t.map(()=>[0,0,0]);let o=0;
  kk.forEach((z,i)=>{for(let j=0;j+1<z;j+=2){const s=rand(2)?1:-1;X[p[o+j]][i]=s;X[p[o+j+1]][i]=-s;}
  if(z%2)X[p[o+z-1]][i]=1;o+=z;});
  const C=X.map(r=>V.map(v=>dot(r,v)));
  const B=[...S.map((r,i)=>[...r,...C[i]]),...D.map((r,j)=>[...t.map(i=>-C[i][j]),...r])];
  if(B.some(r=>r.reduce((a,b)=>a+b,0)!==0))throw Error("regularity");
  let norm=0;
  for(let i=0;i<n+4;i++)for(let j=0;j<n+4;j++){
    const q=(i===j?n+4:0)-1-dot(B[i],B[j]);
    norm+=q*q;
  }
  function T(i,j){return t.reduce((acc,a)=>acc+X[a][i]*t.reduce((s,b)=>s+S[a][b]*X[b][j],0),0);}
  const c=norm-32*(T(0,1)+2*T(0,2));
  if(constant!==null&&c!==constant)throw Error("not deterministic");constant=c;
  boards++;
 }
}
console.log({rectangles,boards});
