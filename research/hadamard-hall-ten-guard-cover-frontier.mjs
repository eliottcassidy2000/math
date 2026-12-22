// Unrestricted <=10-guard cover search. Hall digit budget proof in accompanying note.
// Node.js. All residue tests and height comparisons are exact.
const req=(x,m='check failed')=>{if(!x)throw Error(m)};
const gcd=(a,b)=>b?gcd(b,a%b):a,lcm=(a,b)=>a/gcd(a,b)*b,pop=x=>{let c=0;while(x){x&=x-1n;c++}return c},gb=(a,b)=>{while(b){let t=a%b;a=b;b=t}return a};
const weight=n=>{let w=0;for(let p=2;p*p<=n;p++)while(n%p===0){w+=p-1;n/=p}return w+(n>1?n-1:0)};
const cap=10,MAX=2**(cap-1),Ds=Array.from({length:MAX-1},(_,i)=>i+2).filter(d=>weight(d)<=cap-1),W=Array.from({length:MAX+1},(_,i)=>weight(i)),cache=new Map(),used=Array(MAX+1).fill(0);
const c={},P={},F={},full={};
for(let d of Ds){
 let x=(1n<<BigInt(d))-1n;
 for(let j=1;j<d;j++)if(d%j===0){let g;while((g=gb(x,(1n<<BigInt(j))-1n))>1n)x/=g}
 P[d]=x;
 let A=[];for(let p=3n;p<=10000n&&p*p<=x;p+=2n)if(x%p===0n){A.push(String(p));while(x%p===0n)x/=p}
 if(x>1n&&x<=10000n**2n){A.push(String(x));x=1n}
 full[d]=x===1n;F[d]=A;let y=x,n=A.length;while(y>=10001n){y/=10001n;n++}c[d]=n;
}
function mask(L,d,r){let k=L*MAX*MAX+d*MAX+r;if(cache.has(k))return cache.get(k);let x=0n;for(let t=r;t<L;t+=d)x|=1n<<BigInt(t);cache.set(k,x);return x}
function lift(x,L,N){let y=0n;for(let t=0;t<N;t+=L)y|=x<<BigInt(t);return y}
let found=[],nodes=0,hist=Array(cap+1).fill(0),hi=0;
function go(D,R,L,U,priv){
 nodes++;hist[D.length]++;if(!U){found.push([D,R,L]);return}
 let rem=cap-D.length;if(!rem)return;let H=Math.floor(rem*L/pop(U));hi=Math.max(hi,H);let lo=D.at(-1)||2;
 for(let d of Ds){if(d<lo)continue;if(d>H)break;if(used[d]>=c[d])continue;
  let N=lcm(L,d);if(N>MAX||W[N]>cap-1)continue;let V=lift(U,L,N),Q0=priv.map(x=>lift(x,L,N));
  used[d]++;for(let r=0;r<gcd(L,d);r++){let M=mask(N,d,r),v=V&M;if(!v)continue;let Q=Q0.map(x=>x&~M);if(Q.some(x=>!x))continue;go([...D,d],[...R,r],N,V&~M,[...Q,v]);}used[d]--;
 }
}
go([],[],1,1n,[]);
req(nodes===429723&&hi===512&&found.length===44146);
let twNonbip=0,maxmult=0,obstructions={};
for(let [D,R,L] of found){
 let n=D.length,hits=Array(11).fill(0),adj=Array.from({length:n},()=>[]);
 for(let x=0;x<L;x++)hits[D.reduce((s,d,i)=>s+Number(x%d===R[i]),0)]++;
 req(!hits[0]&&D.every((d,i)=>Array.from({length:L},(_,x)=>x).some(t=>t%d===R[i]&&D.every((e,j)=>i===j||t%e!==R[j]))));
 let m=hits.findLastIndex(x=>x);maxmult=Math.max(maxmult,m);if(m!==2)continue;
 let color=Array(n).fill(-1),bip=true;for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if((R[i]-R[j])%gcd(D[i],D[j])===0){adj[i].push(j);adj[j].push(i)}
 for(let i=0;i<n;i++)if(color[i]===-1){let q=[i];color[i]=0;for(let z=0;z<q.length;z++)for(let w of adj[q[z]])if(color[w]<0){color[w]=1-color[q[z]];q.push(w)}else if(color[w]===color[q[z]])bip=false}
 if(!bip){twNonbip++;let k=n+':'+L;obstructions[k]=(obstructions[k]||0)+1;req(n===10&&L===120)}
}
req(twNonbip===672&&maxmult===3);
function pow(a,n,p){let v=1n;while(n){if(n&1n)v=v*a%p;a=a*a%p;n>>=1n}return v}
let groups=new Map();for(let [D,R,L] of found){let k=D.join(',');if(!groups.has(k))groups.set(k,{D,L,rs:[]});groups.get(k).rs.push(R)}
let mins=[78557n,509203n],minsWitness=[null,null],scans=0,phaseCount=0,maxUnknown=0;
for(let {D,L,rs} of groups.values()){
 const known=D.flatMap((d,i)=>full[d]?[i]:[]),unknown=D.flatMap((d,i)=>!full[d]?[i]:[]),seen=new Set();maxUnknown=Math.max(maxUnknown,unknown.length);
 for(let R of rs)for(let t=0;t<L;t++){
  let Q=R.map((r,i)=>(r+t)%D[i]);for(let i=0;i<D.length;){let j=i+1;while(j<D.length&&D[j]===D[i])j++;if(j>i+1){let q=Q.slice(i,j).sort((a,b)=>a-b);for(let k=i;k<j;k++)Q[k]=q[k-i]}i=j}
  let key=Q.join(',');if(seen.has(key))continue;seen.add(key);phaseCount++;
  function assign(j,x,M,ps){
   if(j===known.length){
    let plus=x===0n?M:x;if(plus%2n===0n)plus+=M;
    for(let s=0;s<2;s++){let k=s===0?plus:2n*M-plus;for(;k<=mins[s];k+=2n*M){scans++;let ok=true;for(let i of unknown){let d=D[i],r=Q[i],p=P[d],e=(k*(1n<<BigInt(r))+(s===0?1n:-1n))%p;if(gb(e<0n?-e:e,p)===1n){ok=false;break}}if(ok&&k<=mins[s]){mins[s]=k;minsWitness[s]={D,Q,ps,unknown}}}}return;
   }
   let i=known[j],d=D[i],r=Q[i];for(let p of F[d].map(BigInt))if(!ps.includes(String(p))){let y=(p-pow(2n,BigInt((d-r)%d),p))%p,z=(y-x%p+p)%p*pow(M%p,p-2n,p)%p;assign(j+1,x+z*M,M*p,[...ps,String(p)])}
  }
  assign(0,0n,1n,[])
 }
}
req(phaseCount===4088432&&scans===785&&mins[0]===78557n&&mins[1]===509203n);
// Verify a genuine named 3-color obstruction and both signed CRT coefficients.
let D=[2,3,4,12,15,20,24,30,40,60],R=[0,0,1,7,2,3,11,5,31,59],names=[3,7,5,13,151,41,241,331,61681,61],a=3330915227087398607n,b=1741907997559600123n;
let hits=Array(11).fill(0),priv=Array(10).fill(0);for(let t=0;t<120;t++){let J=D.flatMap((d,i)=>t%d===R[i]?[i]:[]);hits[J.length]++;if(J.length===1)priv[J[0]]++}
req(hits[1]===72&&hits[2]===48&&priv.every(x=>x>0));
for(let i=0;i<10;i++){
 let p=BigInt(names[i]),d=D[i];for(let q=2n;q*q<=p;q++)req(p%q!==0n);
 req(pow(2n,BigInt(d),p)===1n);for(let j=1;j<d;j++)req(pow(2n,BigInt(j),p)!==1n);
 req((a*pow(2n,BigInt(R[i]),p)+1n)%p===0n&&(b*pow(2n,BigInt(R[i]),p)-1n)%p===0n);
}
const C=[1,2,4,6,5];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)req(((R[C[i]]-R[C[j]])%gcd(D[C[i]],D[C[j]])===0)===(j-i===1||j-i===4));
console.log({nodes,hist,groups:groups.size,phaseCount,scans,twNonbip,maxmult,mins:mins.map(String),minsWitness,obstructions});
