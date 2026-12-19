const primes=[2n,3n,5n], prec=[3,2,1], K=9, D=4;
const vals=(j,h)=>[4,2,1][h]+j*prec[h];
const unit=(j,h)=>1n+primes[h]*BigInt(j);
const b=[];
for(let j=0;j<K;j++){
  let x=0n,M=1n;
  for(let h=0;h<primes.length;h++){
    const p=primes[h], s=p**BigInt(vals(j,h)+prec[h]);
    const a=p**BigInt(vals(j,h))*unit(j,h)%s;
    let inv=1n,A=M%s,e=s-s/p-1n;
    while(e){if(e&1n)inv=inv*A%s;A=A*A%s;e>>=1n;}
    x+=M*(((a-x)*inv%s+s)%s);M*=s;
  }
  const floor=j?BigInt(D+4)*b[j-1]:0n;
  if(x<=floor)x+=M*((floor-x)/M+1n);
  b.push(x);
}
let cells=0;
for(let mask=0;mask<2**K;mask++){
  const js=b.map((_,i)=>i).filter(i=>mask&(1<<i));
  if(js.length<2)continue;
  let row=js.slice(1).map((j,i)=>b[j]-b[js[i]]);
  for(let t=0;t<=D&&row.length;t++){
    for(let i=0;i<row.length;i++){
      if(row[i]<=0n||i>0&&row[i]<=row[i-1])throw Error("monotonicity");
      for(let h=0;h<primes.length;h++){
        const p=primes[h],q=p**BigInt(prec[h]),scale=p**BigInt(vals(js[i],h));
        if(row[i]%scale || (row[i]/scale-(-1n)**BigInt(t+1)*unit(js[i],h))%q)
          throw Error("unit");
      }
      cells++;
    }
    row=row.slice(1).map((v,i)=>v-row[i]);
  }
}
console.log(cells);
