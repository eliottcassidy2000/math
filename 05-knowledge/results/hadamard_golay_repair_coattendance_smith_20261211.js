
const mod=x=>(x%3+3)%3;
const masks=[7,11,44,28,50,21,26,38,41,49];
const B=Array.from({length:5},(_,i)=>masks.map(m=>(m>>i&1)?1:2).concat([1,1]));
B.push([2,0,2,1,1,1,0,0,0,0,1,0]);
const C=B[0].map((_,i)=>B.map(r=>r[i]));
const E=[];for(let a=0;a<12;a++)for(let b=a+1;b<12;b++)E.push([a,b]);
let bags=new Map;
for(let a=0;a<12;a++)for(let b=a+1;b<12;b++)for(let c=b+1;c<12;c++)for(const x of [1,2])for(const y of [1,2]){
 const r=B.map((_,i)=>mod(C[a][i]+x*C[b][i]+y*C[c][i]));
 const f=r.find(v=>v);if(!f)throw 'zero';
 const k=r.map(z=>mod(f*z)).join("");if(!bags.has(k))bags.set(k,[]);bags.get(k).push((1<<a)|(1<<b)|(1<<c));}
const P=[...bags.values()];
if(P.length!==220||P.some(p=>p.length!==4||p.reduce((a,b)=>a|b,0)!==4095))throw 'partitions';
const M=E.map(([i,j])=>P.map(ps=>+ps.some(t=>(t>>i&1)&&(t>>j&1))));
function snf(M){
 const A=M.map(r=>r.map(BigInt)),m=A.length,n=A[0].length,d=[];
 for(let k=0;k<m&&k<n;k++){
  let p=-1,q=-1;
  for(let i=k;i<m;i++)for(let j=k;j<n;j++)if(A[i][j]!==0n&&(p<0||abs(A[i][j])<abs(A[p][q]))){p=i;q=j;}
  if(p<0)break;
  function row(i,j){[A[i],A[j]]=[A[j],A[i]];}
  function col(i,j){for(const r of A)[r[i],r[j]]=[r[j],r[i]];}
  row(k,p);col(k,q);
  for(;;){
   let changed=false;
   for(let i=k+1;i<m;i++)if(A[i][k]){
    const v=A[i][k]/A[k][k];for(let j=k;j<n;j++)A[i][j]-=v*A[k][j];
    if(A[i][k]){row(i,k);changed=true;break;}
   }
   if(changed)continue;
   for(let j=k+1;j<n;j++)if(A[k][j]){
    const v=A[k][j]/A[k][k];for(let i=k;i<m;i++)A[i][j]-=v*A[i][k];
    if(A[k][j]){col(j,k);changed=true;break;}
   }
   if(changed)continue;
   let bad=-1;
   for(let i=k+1;i<m&&bad<0;i++)for(let j=k+1;j<n;j++)if(A[i][j]%A[k][k]){bad=i;break;}
   if(bad<0)break;
   for(let j=k;j<n;j++)A[k][j]+=A[bad][j];
  }
  d.push(String(abs(A[k][k])));
 }
 return d.reduce((z,x)=>(z[x]=(z[x]??0)+1,z),{});
}
function abs(x){return x<0n?-x:x;}
const gram=M.map(a=>M.map(b=>a.reduce((s,x,i)=>s+x*b[i],0)));
for(let i=0;i<E.length;i++)for(let j=0;j<E.length;j++)if(gram[i][j]!== (i===j?40:E[i].some(v=>E[j].includes(v))?4:8))throw 'Gram';

const slices=[true,false].map(b=>P.map((p,i)=>(p.some(t=>(t&3072)===3072)===b)?i:-1).filter(i=>i>=0));
if(slices[0].length!==40||slices[1].length!==180)throw "slice sizes";
const all=snf(M),same=snf(M.map(row=>slices[0].map(i=>row[i]))),apart=snf(M.map(row=>slices[1].map(i=>row[i])));
if(JSON.stringify([all,same,apart])!==JSON.stringify([{1:39,5:15,10:1},{1:28,3:1},{1:38,5:15,10:1}]))throw ["Smith",all,same,apart];
console.log(all,same,apart);
