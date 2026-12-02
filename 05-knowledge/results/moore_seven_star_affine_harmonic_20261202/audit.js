const assert=require('node:assert/strict');
const M=7;
const range=n=>Array.from({length:n},(_,i)=>i);
const mod=(x,m=7)=>(x%m+m)%m;
const mul=([a,b],[c,d])=>[mod(a*c-b*d),mod(a*d+b*c)];
const K=range(49).map(a=>[a/7|0,a%7]);
const U=K.filter(([a,b])=>mod(a*a+b*b)===1);
const conic={};for(const [a,b] of K.slice(1)){
 const cnt=range(7).map(()=>0);for(const w of U)cnt[mod(2*mul([a,b],w)[0])]++;
 const k=cnt.filter(x=>x).sort().join();conic[k]=(conic[k]??0)+1;
}
const P=29;
const pow=(a,k)=>{let r=1;while(k--)r=r*a%P;return r;};
const root=range(P).find(a=>a>1&&pow(a,7)===1);
const sub=range(128).map(m=>range(7).filter(j=>m>>j&1));
let fail=[];
for(const a of sub)for(const b of sub)if(a.length===b.length&&a.length){
 const x=a.map(i=>b.map(j=>pow(root,i*j)));
 let ok=true;
 for(let i=0;i<a.length;i++){
  let j=i;while(j<a.length&&!x[j][i])j++;
  if(j===a.length){ok=false;break;}
  [x[i],x[j]]=[x[j],x[i]];
  const v=pow(x[i][i],P-2);
  for(let k=i+1;k<a.length;k++){const u=x[k][i]*v%P;for(let l=i;l<a.length;l++)x[k][l]=mod(x[k][l]-u*x[i][l],P);}
 }
 if(!ok)fail.push([a,b]);
}
console.log({conic,root,failedMinorCount:fail.length});
let good=0, nonAffine=0;
for(let i=0;i<7**7;i++){
  let n=i;const f=range(7).map(()=>{const j=n%7;n=n/7|0;return j;});
  let goodD=1;
  for(let d=0;d<7;d++){
   let bits=0;for(let x=0;x<7;x++)bits|=1<<mod(f[x]+d*x);
   if(bits===127)goodD++;
  }
  if(goodD>=4){good++;if(f.some((y,x)=>y!==mod(f[0]+(f[1]-f[0])*x)))nonAffine++;}
}
console.log({good,nonAffine});

assert.deepEqual(conic,{'1,1,2,2,2':24,'2,2,2,2':24});
assert.equal(fail.length,0);
assert.equal(good,49);assert.equal(nonAffine,0);
const hist=[0,0];
for(let m=0;m<6**6;m++){
 let x=m;const a=range(6).map(()=>{const y=x%6;x=x/6|0;return y;});
 if(a.some((v,i)=>v===i))continue;
 const r=range(6).map(()=>0);a.forEach(i=>r[i]++);let z=r.filter(x=>x===0).length;
 if(z<=1)hist[z]++;
}
assert.deepEqual(hist,[265,3840]);
console.log({minimalTransferTables:hist});
