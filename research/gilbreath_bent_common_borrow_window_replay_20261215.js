let state=1783;
const rand=n=>{state=(Math.imul(1664525,state)+1013904223)>>>0;return (state>>>12)%n};
const bin=(x,j)=>+(j>=0&&(j&~x)===0);
function rank(rows){
  const p=new Map();
  for(let x of rows)while(x){let h=x&-x;if(p.has(h))x^=p.get(h);else{p.set(h,x);break;}}
  return p.size;
}
for(let run=0;run<4096;run++){
  const P=1<<(3+rand(4)),n=P*(1+rand(5))+rand(P),w=rand(Math.min(n+1,P-1)),e=rand(P);
  const dirs=Array(n).fill(0);
  for(let r=0;r<w;r++){let a=rand(n);while(dirs[a])a=(a+1)%n;dirs[a]=1;}
  const L=Array(n+1).fill(0);
  for(let t=n-1;t>=0;t--)L[t]=L[t+1]+dirs[t];
  const eta=rand(2),b=dirs.map(_=>+(rand(11)===0));
  let v=eta;
  const F=Array(n+1).fill(0),coeff=Array(n+1);
  coeff[n]=eta;
  for(let t=n-1;t>=0;t--){v^=b[t];coeff[t]=dirs[t]?b[t]:v;}
  for(let x=0;x<=n;x++)for(let t=0;t<=n;t++)if(coeff[t])F[x]^=bin(x-L[t],t);
  let row=F;
  for(let t=0;t<n;t++){
    const sib=L[t+1]+ +(L[t]===L[t+1]);
    if(row[sib]!==b[t])throw Error("sibling");
    row=row.slice(1).map((a,i)=>a^row[i]);
  }
  if(row[0]!==eta)throw Error("apex");
  const A=Array.from({length:Math.floor(n/P)},(_,q)=>{
    let z=0n;
    for(let u=w+1;u<=w+Math.min(P-e,P-w-1);u++)z=(z<<1n)|BigInt(F[q*P+u]);
    return z;
  });
  if(rank(A)>b.reduce((s,x)=>s+x,0)+2*(w+1)+eta)throw Error("rank");
}
console.log("4096 checks");
