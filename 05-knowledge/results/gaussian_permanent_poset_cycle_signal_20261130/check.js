'use strict';
const A=require('node:assert/strict');
const range=n=>Array.from({length:n},(_,i)=>i);
const perms=v=>v.length?v.flatMap((a,i)=>perms(v.filter((_,j)=>j!==i)).map(p=>[a,...p])):[[]];
const fact=n=>range(n).reduce((a,j)=>a*BigInt(j+1),1n);
const pop=n=>{let v=0;for(;n;n&=n-1)v++;return v;};
let checked=0,mats=0;
for(let n=1;n<=5;n++){
 const V=range(n),P=perms(V),pairs=V.flatMap(i=>V.filter(j=>j>i).map(j=>[i,j]));
 for(let u=0;u<1<<pairs.length;u++){
  const X=V.map(()=>V.map(()=>0));pairs.forEach(([i,j],p)=>{if(u>>p&1)X[j][i]=1;else X[i][j]=1;});
  const H=P.filter(p=>p.every((v,i)=>!i||X[p[i-1]][v])).length;
  const per=new Int32Array(1<<n),det=new Int32Array(1<<n);let norm=0;
  for(const p of P){
   if(!p.every((j,i)=>i===j||X[i][j]))continue;
   const S=p.reduce((s,j,i)=>s|((i!==j)<<i),0),seen=new Set();let k=0,e=0;
   for(const i of V)if(!seen.has(i)){
    let j=i,l=0;do{seen.add(j);l++;j=p[j];}while(j!==i);
    if(l>1){k++;if(l%2===0)e++;}
   }
   per[S]++;det[S]+=e%2?-1:1;
   if(!e)norm+=2**k;
  }
  let convolution=0;
  for(let S=0;S<1<<n;S++)for(let R=0;R<1<<n;R++)if(!(S&R))convolution+=per[S]*det[R];
  A(H===norm&&H===convolution);checked++;
 }
 for(let seed=0;seed<12;seed++){
  const X=V.map(i=>V.map(j=>BigInt(((13*i+7*j+5*i*j+seed*(i+j+1))%11)-5)));
  const polys=Array.from({length:n+1},()=>new Map());
  for(const p of P)for(let S=0;S<1<<n;S++){
   let m=1n,key=0n;p.forEach((j,i)=>{if(S>>i&1)m*=X[i][j];else key|=1n<<BigInt(i*n+j);});
   const bag=polys[pop(S)];bag.set(key,(bag.get(key)||0n)+m);
  }
  const f2=X.flat().reduce((u,x)=>u+x*x,0n);
  for(let k=0;k<=n;k++){
   let sub=0n;
   for(let S=0;S<1<<n;S++)if(pop(S)===k)for(let R=0;R<1<<n;R++)if(pop(R)===k){
    const rr=V.filter(i=>S>>i&1),cc=V.filter(j=>R>>j&1);
    const p=perms(cc).reduce((a,p)=>a+p.reduce((v,j,i)=>v*X[rr[i]][j],1n),0n);sub+=p*p;
   }
   const l2=[...polys[k].values()].reduce((a,x)=>a+x*x,0n);
   A(l2===fact(n-k)*sub&&sub<=f2**BigInt(k));
  }
  mats++;
 }
}
console.log(checked,'labeled tournaments through n=5: paths = Gaussian cycle-chaos L2 = squarefree perm-det.');
console.log(mats,'integer matrices through n=5: exact coefficient norms and Frobenius bounds.');
