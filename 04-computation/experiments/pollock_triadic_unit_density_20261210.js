// Exact conditional norm densities at fixed unit products, including the singular target.
function expected(D,k){
  if(D%27===9)return 18;
  if(D%81===54)return 9;
  if(D%81)return 0;
  if(!D)return 18;
  while(D%3===0)D/=3;
  return 9+(D%3===1?18:0);
}
const out=[];
for(let k=4;k<=6;k++){
  const M=3**k, mod=x=>((x%M)+M)%M;
  const sq=Array.from({length:M/3},(_,i)=>1+3*i);
  const inv=new Int32Array(M);
  for(let x of sq){
    let y=1;
    for(let j=1;j<k;j++)y=mod(y*(2-x*y));
    if(x*y%M!==1)throw Error("inverse");
    inv[x]=y;
  }
  for(let [P,T] of [[1,1],[8,4],[2,null],[4,null]]){
    const count=new Int32Array(M);
    for(let x of sq)for(let y of sq)count[mod(x+y+P*P*inv[mod(x*y)])]++;
    for(let N=0;N<M;N++){
      const f=T===null?((N-2-P*P)%9===0?9:0):expected(mod(N*inv[T]-3),k);
      if(count[N]*M!==f*sq.length**2)throw Error(JSON.stringify({k,P,N,f,count:count[N]}));
    }
    out.push([k,P,[...new Set([...count].map(v=>v*M/sq.length**2))].sort((a,b)=>a-b)]);
  }
}
console.log(JSON.stringify(out));
