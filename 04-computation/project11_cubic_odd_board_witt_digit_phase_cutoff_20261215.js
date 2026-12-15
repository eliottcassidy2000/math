// Exact finite audit of irreducible cubic odd-board digit support.
// Run: node 04-computation/project11_cubic_odd_board_witt_digit_phase_cutoff_20261215.js

function mod(x,m){return (x%m+m)%m}
function pow(a,n,m){let z=1n;for(;n;n>>=1n,a=mod(a*a,m))if(n&1n)z=mod(z*a,m);return z;}
function pp(p,J,k){
 const P=BigInt(p),j=BigInt(J),m=P**BigInt(k+1);
 function mul(a,b){const c=Array(5).fill(0n);for(let i=0;i<3;i++)for(let l=0;l<3;l++)c[i+l]+=a[i]*b[l];
   for(let r=4;r>=3;r--){c[r-3]+=j*c[r];c[r-2]-=j*c[r];}return c.slice(0,3).map(x=>mod(x,m));}
 function power(n){let a=[0n,1n,0n],z=[1n,0n,0n];for(;n;n>>=1n,a=mul(a,a))if(n&1n)z=mul(z,a);return z;}
 const H=[0n];
 for(let i=1;i<=k;i++){
  const [a,,c]=power(P**BigInt(i));let t=3n*a-2n*j*c;
  for(let l=1;l<i;l++)t-=P**BigInt(l)*pow(H[l],P**BigInt(i-l),m);
  t=mod(t,m);const scale=P**BigInt(i);if(t%scale)throw Error("ghost");H.push(t/scale);
 }
 return H.slice(1).map(x=>Number(x%P));
}
function normal(p,J){
 const P=BigInt(p),o=pow(BigInt(J),P-2n,P);
 function mul(a,b){const c=Array(5).fill(0n);for(let i=0;i<3;i++)for(let l=0;l<3;l++)c[i+l]+=a[i]*b[l];
   for(let r=4;r>=3;r--){c[r-3]+=o*c[r];c[r-1]+=c[r];}return c.slice(0,3).map(x=>mod(x,P));}
 function power(n){let a=[0n,1n,0n],z=[1n,0n,0n];for(;n;n>>=1n,a=mul(a,a))if(n&1n)z=mul(z,a);return z;}
 const q=power(P),Q=power(P*P);return mod(q[2]*Q[0]-q[0]*Q[2],P)!==0n;
}

const limit=809, mark=new Uint8Array(limit+1), primes=[];
for(let p=2;p<=limit;p++)if(!mark[p]){if(p>2)primes.push(p);for(let k=p*p;k<=limit;k+=p)mark[k]=1;}
let cases=0,last=[],stats={},bound=0;
const residues=H=>new Set(H.flatMap((v,i)=>v?[(i+1)%3]:[])).size;
for(const p of primes){
 const inv=Array(p).fill(0);inv[1]=1;
 for(let i=2;i<p;i++)inv[i]=(p-Math.floor(p/i)*inv[p%i]%p)%p;
 const reduc=new Uint8Array(p);
 for(let x=0;x<p;x++)if(x!==1)reduc[(x*x%p*x%p)*inv[(1-x+p)%p]%p]=1;
 for(let j=1;j<p;j++)if(!reduc[j]){
  cases++;
  let H=pp(p,j,3);
  if(residues(H)<3)H=pp(p,j,9);
  const z=H.findIndex((_,i)=>residues(H.slice(0,i+1))===3)+1;
  if(!z||z>6)last.push([p,j,H,z]);
  bound=Math.max(bound,z);stats[z]=(stats[z]??0)+1;
 }
}
console.log({cases,bound,stats,last:last.slice(0,50),lateCount:last.length});