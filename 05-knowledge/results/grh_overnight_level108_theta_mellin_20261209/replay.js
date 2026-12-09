// node replay.js [bound]  (exact integer check of the three arithmetic readers)
const N=Number(process.argv[2]||5000);
const a=Array(N+1).fill(0), b=a.slice(), theta=a.slice();
a[1]=1;
for(const step of [6,18]) for(let k=step;k<N;k+=step)
  for(let j=N;j>=k;j--) a[j]-=a[j-k];
const S=Math.ceil(Math.sqrt(N))+1;
for(let r=-S;r<=S;r++) for(let s=-S;s<=S;s++){
  const k=1+6*(r*(3*r-1)/2+3*s*(3*s-1)/2);
  if(k<=N) b[k]+=(r+s)%2 ? -1 : 1;
}
for(let x=-S;x<=S;x++)for(let y=-S;y<=S;y++){
 const u=x*x+27*y*y, v=4*x*x+2*x*y+7*y*y;
 if(u<=N&&u%2&&u%3) theta[u]++;
 if(v<=N&&v%2&&v%3) theta[v]--;
}
let primeChecks=0;
for(let n=1;n<=N;n++){
 if(a[n]!==b[n]||2*a[n]!==theta[n]) throw Error(JSON.stringify({n,a:a[n],b:b[n],theta:theta[n]}));
 if(n<5) continue;
 let prime=true;
 for(let d=2;d*d<=n;d++) if(n%d===0) {prime=false;break;}
 if(!prime)continue;
 let roots=0;
 for(let x=0;x<n;x++) if(((x*x%n)*x)%n===2) roots++;
 if(a[n]!==roots-1) throw Error(JSON.stringify({n,roots,a:a[n]}));
 primeChecks++;
}
console.log({N,primeChecks,nonzero:a.filter(Boolean).length,sturm:a.slice(0,19)});
