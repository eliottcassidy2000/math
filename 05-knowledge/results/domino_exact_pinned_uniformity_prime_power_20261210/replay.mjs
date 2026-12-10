function check(p,d,same,kind){
  const n=p**d,k=n+Number(same),target=same?0:1;
  const mod=(x,m)=>(x%m+m)%m;
  const axpy=(x,y,a)=>{
    let z=0,s=1;
    for(let i=0;i<d;i++,s*=p){z+=mod(Math.floor(x/s)%p+a*(Math.floor(y/s)%p),p)*s;}
    return z;
  };
  let D=Array.from({length:p},()=>Array(n).fill(0n));D[0][0]=1n;
  for(let j=1;j<=k;j++){
    const E=Array.from({length:p},()=>Array(n).fill(0n));
    for(let r=0;r<p;r++)for(let v=0;v<n;v++)if(D[r][v])for(let e=1;e<p;e++){
      let w=kind==="elementary"?axpy(v,(j-1)%n,e):mod(v+(j-Number(same))*e,n);
      E[(r+e)%p][w]+=D[r][v];
    }
    D=E;
  }
  const row=D[target],want=row[0];
  if(!want||row.some(x=>x!==want))throw Error("distribution is not uniform");
  return [p,d,same,kind,n,k,String(want)];
}
const report=[];
for(const [p,d] of [[3,1],[3,2],[3,3],[5,1],[5,2],[7,1]])
  for(const s of [false,true])for(const kind of ["elementary","cyclic"])report.push(check(p,d,s,kind));
console.log(report);
