function trial(n){
 const mask=(1n<<BigInt(n))-1n;
 const shift=x=>((x>>1n)|(x<<(BigInt(n)-1n)))&mask;
 const cut=x=>{
  let C=0n;
  for(let i=0;i<n;i++)if((x>>BigInt(i))&1n)for(let j=i+1;j<n;j++)if(!((x>>BigInt(j))&1n))C+=1n<<BigInt(Math.max(0,j-i-2));
  return C;
 };
 const bits=x=>Array.from({length:n},(_,i)=>Number(x>>BigInt(i)&1n));
 let counts=Array.from({length:n},()=>[0,0]), cases=0;
 for(let j=0;j<(1<<n);j++){
  let x=BigInt(j);
  for(let t=0;t<n;t++){
   if((x&1n)&&!(x>>(BigInt(n)-1n)&1n)){
    const b=bits(x), C=cut(x);
    counts[t][Number(C&1n)]++;
    for(let s=1;(1<<s)<=n;s++){
     const m=n>>s;if(t<n-m)continue;
     const q=(1n<<BigInt(s))-1n;
     let rim=0n;
     for(let d=1;d<=s+1;d++)for(let i=n-d;i<n;i++)rim+=BigInt(b[i]*(1-b[i+d-n]))<<BigInt(Math.max(0,d-2));
     if(((C+rim)&q)!==0n)throw Error("wrap");
     cases++;
    }
   }
   x^=shift(x);
  }
 }
 for(let t=0;t<n/2-1;t++){
 const [a,b]=counts[t];if(Math.abs(a-b)*2**(n/2-t-1)!==a+b||!a&&!b)throw Error("Gauss bias");
 }
 for(let t=n/2;t<n;t++)if(counts[t][1])throw Error("lock");
 if(counts[n/2-1][0]!==counts[n/2-1][1]||!counts[n/2-1][0])throw Error("threshold");
 return {n,counts,cases};
}
console.log([4,8,16].map(trial));