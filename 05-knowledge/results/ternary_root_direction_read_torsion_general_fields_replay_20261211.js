// Run with node. The proof's p²-annihilation turns mod-p² ranks into exact Smith multiplicities.
function reads(p,n,extra=[]){
 const mod=(x,q=p)=>(x%q+q)%q,r=n-1,M=p**r;
 const v=Array.from({length:M},(_,i)=>Array.from({length:r},(_,j)=>Math.floor(i/p**j)%p));
 const dirs=[];for(let a=0;a<n;a++)for(let b=a+1;b<n;b++)dirs.push(Array.from({length:r},(_,j)=>+(j===a)-+(j===b)));dirs.push(...extra);
 const rows=[];for(const d of dirs){const seen=new Uint8Array(M);for(let i=0;i<M;i++)if(!seen[i]){
 const R=new Int16Array(M);for(let t=0;t<p;t++){let j=0;for(let k=0;k<r;k++)j+=mod(v[i][k]+t*d[k])*p**k;R[j]=seen[j]=1;}rows.push(R);
 }}return rows;
}
function ranks(p,A){const M=A[0].length, Q=p*p;const mod=(v,q)=>((v%q)+q)%q;
 let i=0;for(let j=0;j<M&&i<A.length;j++){
 let k=i;while(k<A.length&&!(A[k][j]%p))k++;if(k===A.length)continue;
 [A[i],A[k]]=[A[k],A[i]];const f=A[i][j];let inv=1;while(f*inv%Q!==1)inv++;
 for(let r=i+1;r<A.length;r++)if(A[r][j]){const b=A[r][j]*inv%Q;for(let s=0;s<M;s++)A[r][s]=mod(A[r][s]-b*A[i][s],Q);}
 i++;
 }
 const alpha=i; if(A.slice(i).some(row=>row.some(v=>v%p)))throw Error('bad rank');
 for(let r=i;r<A.length;r++)for(let s=0;s<M;s++)A[r][s]/=p;
 for(let j=0;j<M&&i<A.length;j++){
 let k=i;while(k<A.length&&!A[k][j])k++;if(k===A.length)continue;
 [A[i],A[k]]=[A[k],A[i]];const f=A[i][j];let inv=1;while(f*inv%p!==1)inv++;
 for(let r=i+1;r<A.length;r++)if(A[r][j]){const b=A[r][j]*inv%p;for(let s=0;s<M;s++)A[r][s]=mod(A[r][s]-b*A[i][s],p);}
 i++;
 }return [alpha,i-alpha];
}
for(const p of [2,3,5,7,11]){
 const [units,p1]=ranks(p,reads(p,4));
 const free=Math.max(0,(p-1)*(p-2)*(p-3)),p2=p**3-free-units-p1;
 if(p>=3&&(units!==6*p*p-15*p+14||p1+p2!==4*p-8||p2!==1))throw Error('Smith mismatch');
 if(p===2&&(units!==7||p1!==1||p2!==0))throw Error('binary mismatch');
 console.log({p,free,units,p1,p2});
}
