// Monsky elimination and a fixed-point fixed-grid enclosure of L'(E_n,1).
// Run: node magic_square_rank_cutoff_replay_20261209.js
function factors(n) {
  const p=[]; for(let k=2;k<=n;k++) if(n%k===0) {
    n/=k; if(n%k===0) return null; p.push(k);
  }
  return p;
}
function modpow(a,k,p){let r=1;a=(a%p+p)%p;while(k){if(k&1)r=r*a%p;a=a*a%p;k>>=1;}return r;}
function monsky(n,ps){
 const p=ps.filter(x=>x>2),t=p.length,
   A=p.map((a,i)=>p.map((b,j)=>Number(i!==j&&modpow(b,(a-1)/2,a)===a-1)));
 for(let i=0;i<t;i++) A[i][i]=A[i].reduce((s,x)=>s^x,0);
 const z=(u,i)=>Number(modpow(u,(p[i]-1)/2,p[i])===p[i]-1);
 const m=Array.from({length:2*t},(_,i)=>Array.from({length:2*t},(_,j)=>{
   const a=i%t,b=j%t,d=a===b;
   if(i<t)return j<t?d*z(2,a):A[a][b]^(d*z(2,a));
   if(n&1)return j<t?A[a][b]^(d*z(-2,a)):d*z(2,a);
   return j<t?A[b][a]^(d*z(2,a)):d*z(-1,a);
 }));
 let rank=0;
 for(let j=0;j<2*t;j++){
   let v=m.findIndex((r,i)=>i>=rank&&r[j]); if(v<0) continue;
   [m[rank],m[v]]=[m[v],m[rank]];
   for(let i=rank+1;i<2*t;i++) if(m[i][j]) for(let k=j;k<2*t;k++) m[i][k]^=m[rank][k];
   rank++;
 }
 return 2*t-rank;
}
function certify(cases){
const Q=10n**20n,P=314159265358979323846n,H=16, HB=BigInt(H);
const ceil=(a,b)=>(a+b-1n)/b;
function isq(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){const y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
const defs=cases.map(n=>{const N=BigInt((n&1?32:16)*n*n);return {n,N,M:Number(isq(4n*N))+1};});
const max=Math.max(...defs.map(x=>x.M)), spf=new Int32Array(max+1), primes=[];
for(let p=2;p<=max;p++)if(!spf[p]){primes.push(p);for(let j=p;j<=max;j+=p)if(!spf[j])spf[j]=p;}
const base=new Int32Array(max+1);
for(const p of primes){if(p%4!==1)continue;const l=new Int8Array(p);l.fill(-1);l[0]=0;for(let x=1;x<p;x++)l[x*x%p]=1;for(let x=0;x<p;x++)base[p]-=l[(x*(x*x%p)-x+p)%p];}
function pow(a,k,p){let r=1;a%=p;while(k){if(k&1)r=r*a%p;a=a*a%p;k>>=1;}return r;}
return defs.map(({n,N,M})=>{
  const a=new Int32Array(M+1);a[1]=1;
  for(let j=2;j<=M;j++){const p=spf[j],m=j/p;if(p===2||n%p===0){a[j]=0;continue;}
    const ap=base[p]*(pow(n,(p-1)>>1,p)===1?1:-1);
    if(m%p!==0)a[j]=ap*a[m];else a[j]=ap*a[m]-p*a[m/p];}
  const sq=isq(N*Q*Q), dl=2n*P*Q/((sq+1n)*HB), du=ceil(2n*(P+1n)*Q,sq*HB);
  const rl=Q-du+du*du/(2n*Q)-ceil(du**3n,6n*Q*Q);
  const ru=Q-dl+ceil(dl*dl,2n*Q);
  const top=(M+1)*H, lows=Array(top+1), ups=Array(top+1);lows[0]=ups[0]=Q;
  for(let k=1;k<=top;k++){lows[k]=lows[k-1]*rl/Q;ups[k]=ceil(ups[k-1]*ru,Q);}
  let L=0n,U=ceil(ups[top]*Q,BigInt(top)*dl),tl=0n,tu=0n;
  for(let k=top-1;k>=H;k--){
    L+=lows[k+1]/BigInt(k+1);U+=ceil(ups[k],BigInt(k));
    if(k%H)continue;const j=BigInt(k/H), v=2n*BigInt(a[k/H]);
    if(v>=0n){tl+=v*L/j;tu+=ceil(v*U,j);}
    else{tl-=ceil(-v*U,j);tu-=(-v*L)/j;}
  }
  const tail=ceil(4n*ups[top]*Q*Q,BigInt(top)*dl*(Q-ups[H]));tl-=tail;tu+=tail;
  if(tl<=0n)throw Error("nonpositive "+n);
  return {n,N:Number(N),M,lo:Number(tl/10n**17n)/1000,hi:Number(ceil(tu,10n**17n))/1000};
});
}
const counts={}, cases=[];
for(let n=1;n<1254;n++){const f=factors(n);if(!f)continue;const k=monsky(n,f);counts[k]=(counts[k]??0)+1;if(k>2){if(![5,6,7].includes(n%8))throw Error("Unexpected root number");cases.push(n);}}
if(JSON.stringify(counts)!=='{"0":207,"1":373,"2":169,"3":13}') throw Error("Unexpected Monsky census");
const bounds=certify(cases);
if(monsky(1254,[2,3,11,19])!==3)throw Error("Unexpected nullity");
console.log({counts,bounds});
