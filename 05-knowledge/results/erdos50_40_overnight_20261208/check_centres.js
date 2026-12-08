// Node.js or code-mode; integer arithmetic throughout.
function fail(msg) { throw Error(msg); }
function bin(n,k) { if (k>n) return 0n; let t=1n; for(let j=1;j<=k;j++) t=t*BigInt(n-j+1)/BigInt(j); return t; }
let nChecks=0;
for(let n=2;n<=100;n++){
  let p=Array(2*n+1).fill(0);
  for(let i=1;i<=n;i++)for(let j=i+1;j<=n;j++)p[i+j]++;
  for(let k=1;k<=6;k++){
    let m=n>>1,e=n&1, lhs=p.reduce((t,j)=>t+bin(j,k),0n);
    let rhs=4n*bin(m,k+1)+BigInt(1+2*e)*bin(m,k);
    if(lhs!==rhs)fail("triangular centre census"); nChecks++;
  }
}
let pairs=0;
for(let n=3;n<=75;n++)for(let s=3;s<=2*n-1;s++)for(let t=s+1;t<=2*n-1;t++){
  let parent=Array.from({length:n+1},(_,i)=>i);
  let find=i=>{while(i!==parent[i])i=parent[i];return i};
  for(let u of [s,t])for(let i=1;i<u-i;i++)if(u-i<=n){
    let a=find(i), b=find(u-i);if(a===b)fail("unexpected two-centre cycle");parent[a]=b;
  }
  pairs++;
}
for(let s=1;s<=4;s++){
  let words=[];
  for(let mask=0;mask<1<<(2*s);mask++){
    let k=0,v=0;for(let j=0;j<2*s;j++)if(mask>>j&1){k++;v+=3**j}
    if(k===s)words.push(v);
  }
  let freq=new Map(),mx=0;
  for(let i=0;i<words.length;i++)for(let j=i;j<words.length;j++){
    let sum=words[i]+words[j], cnt=(freq.get(sum)||0)+1;
    freq.set(sum,cnt); mx=Math.max(mx,cnt);
  }
  if(BigInt(2*mx)!==bin(2*s,s))fail("digit cap");
}
console.log({nChecks,pairs,digitCaps:4});
