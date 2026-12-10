// Replay with node. Products stay below 2^53 for the given limit.
const limit=2_000_000, prime=new Uint8Array(limit+1);
prime.fill(1,2);
for(let i=2;i*i<=limit;i++)if(prime[i])for(let j=i*i;j<=limit;j+=i)prime[j]=0;
function pow(a,k,l){
  a=(a%l+l)%l;
  let z=1;
  while(k){if(k%2)z=z*a%l;a=a*a%l;k=Math.floor(k/2);}
  return z;
}
const counts=[];
for(const w of [4,8,16]){
  let eligible=0,total=0,first=[];
  for(let l=w+1;l<=limit;l+=w){
    if(!prime[l]||(l-1)/w%2===0)continue;
    eligible++;
    const e=(l-1)/w;
    let z=0;
    for(let a=2;!z;a++){
      const t=pow(a,e,l);
      if(pow(t,w/2,l)===l-1)z=t;
    }
    let sites=[];
    for(let g=1;g<w/2;g+=2){
      let yes=true;
      if(w>4)for(let j=1;j<w/2;j+=2){
        const t=pow(z,(g*j)%w,l), s=3*j>w?-1:1;
        if(pow(s*(1+t+pow(t,l-2,l)),e,l)!==1){yes=false;break;}
      }
      if(yes)sites.push(g);
    }
    if(sites.length>1)throw Error("more than one clean conjugate pair");
    if(sites.length){total++; if(first.length<12)first.push([l,pow(z,sites[0],l)]);}
  }
  counts.push({w,eligible,total,first});
}
const expected=[[37300,37300],[18519,4630],[9287,6]];
if(JSON.stringify(counts.map(x=>[x.eligible,x.total]))!==JSON.stringify(expected))throw Error("prime census mismatch");
console.log(JSON.stringify(counts));
