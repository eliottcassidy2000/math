# The actual odd cap-nine ceiling drops to 263 through 10^42

The [one-slack audit](https://github.com/eliottcassidy2000/math/blob/ac2ffd6335c266d82cdcc047c9b797612531791f/research/gilbreath-cap-nine-265-excluded-through-1e46.md) rules out actual 265-gap runs through 10^46 in {2,6,10,14,18}. At starts up to **10^42**, there is no actual 264-gap run either. Thus the unconditional ceiling is **263 through 10^42**, and **264 through 10^46**. Neither says a run of the stated ceiling occurs. The all-height sharp admissible ceiling is still 266.

The through-61 threshold sweep has exactly six phases reaching 264: four peak at 264 and two at 266. There are sixteen named starts. The exact path intersection can now fall to 168 compulsory marks; both of these low-core cases use the stronger single-prime mask below. The final CRT audit has 1,330,510 starts and rejects each with a divisor at most 181. Small starts ≤499 have at most eight gaps.

## Keep possible whole paths, rather than just surviving compulsory marks

Fix a start and a new prime p. For each allowed vertex and remaining slack, store the residues of the **actual full prime start modulo p** that permit a suffix of the requested length. This is the [slack phase transfer](https://github.com/eliottcassidy2000/math/blob/81eb2796f7577986fa611aa8570220a0120b33f1/research/gilbreath-cap-nine-wheel-slack-phase-transfer.md) run backwards. The bit forbidden at index i is the start residue −2(i−s) mod p; OR the masks of eligible successors after subtracting the edge slack, then clear that bit. The mask at the root tests existence of a *single whole surviving path* after the prime's deletion. Across primes we only intersect necessary constraints; we do not claim that per-prime witnesses can be combined into an actual path. This is safe for exclusion.

For example, at half-index start 7599 in its sparse-core phase, prime 97 leaves eight residues if only the 168 compulsory marks are tested. Exactly three of those residues permit a full 264-gap path. That is a genuine gain from retaining the path correlations. Below, whole-path guards are used at primes 67 through 113 for the two sparse-core cases, and the compulsory marks handle all other appropriate guards. All large heights and CRT representatives are stored as integers.

## Exact replay

```js
const rows=[];
function onRow(w){rows.push(w);}

const M=15015,cut=4729,G=[1,3,5,7,9],base=[3,5,7,11,13],X=[];
for(let i=0;i<M;i++)if(base.every(p=>(2*(i+cut)+1)%p))X.push(i);
const D=new Int16Array(M),Q=[17,19,23,29,31,37,41,43,47,53,59,61,67];
const mods=Q.map(p=>Uint8Array.from({length:M},(_,i)=>(i+cut)%p));
function scan(R){
 D.fill(-1);let max=0,end=0;
 outer:for(let i of X){
  for(let j=0;j<R.length;j++)if(mods[j][i]===R[j])continue outer;
  let z=-1;for(let g of G)if(i>=g&&D[i-g]>z)z=D[i-g];
  D[i]=z+1;if(D[i]>max){max=D[i];end=i;}
 }
 return {max,end};
}
const A=[];
for(let a=0;a<17;a++)for(let b=0;b<19;b++)for(let c=0;c<23;c++){
 const R=[a,b,c];A.push({R,...scan(R)});
}
A.sort((a,b)=>b.max-a.max);
if(A[0].max!==367)throw Error("base");
const cache=new Map();
function children(R){
 const key=R.join(',');if(cache.has(key))return cache.get(key);
 const V=X.filter(i=>R.every((r,j)=>mods[j][i]!==r)), w=mods[R.length];let a=[];
 for(let j=0;j<Q[R.length];j++){
  D.fill(-1);let max=0,end=0;
  for(const i of V){if(w[i]===j)continue;
    const z=i>=9?Math.max(D[i-1],D[i-3],D[i-5],D[i-7],D[i-9]):Math.max(D[i-1]??-1,D[i-3]??-1,D[i-5]??-1,D[i-7]??-1,D[i-9]??-1);
    D[i]=z+1;if(D[i]>max){max=D[i];end=i;}
  }a.push({R:[...R,j],max,end});
 }
 a.sort((a,b)=>b.max-a.max);cache.set(key,a);return a;
}
for(let depth=12;depth<=12;depth++){
 let best=264,winners=[],tested=Array(depth).fill(0);
 for(const seed of [[8,8,6,9,16,16,29,30,27,17,57],[12,15,12,12,25,13,20,20,41,51,30]]){
 let rr=seed;while(rr.length<depth){rr=children(rr)[0].R;}scan(rr);
 }
 function walk(list){
  for(const z of list){
   if(z.max<best)break;
   const k=z.R.length;tested[k-1]++;
   if(k===depth){
    
    const {end}=scan(z.R);let p=end,w=[];
    while(D[p]>0){
     let g=G.find(g=>p>=g&&D[p-g]===D[p]-1);w.push(g);p-=g;
    }
    winners.push({R:z.R,max:z.max,start:p+cut,span:end-p,word:w.reverse().join("")});
   }else walk(children(z.R));
  }
 }
 walk(A);
 
 onRow({p:Q[depth-1],best,winners,tested});
}


function catalog(R,L){
 const {max}=scan(R),d=max-L,B=new Int16Array(M).fill(-1);
 if(d<0)return [];
 for(let i=M-1;i>=0;i--)if(D[i]>=0){let a=0;for(const h of G)if(i+h<M&&B[i+h]>=0)a=Math.max(a,1+B[i+h]);B[i]=a;}
 const C=Array.from({length:d+1},()=>Array(M).fill(0n));
 for(let i=M-1;i>=0;i--)if(B[i]>=0)for(let j=0;j<=d&&j<=B[i];j++){
  if(j===B[i]){C[j][i]=1n;continue;}
  let z=0n;for(const h of G){const k=i+h;if(k<M&&B[k]>=0){const u=j-(B[i]-B[k]-1);if(u>=0)z+=C[u][k];}}
  C[j][i]=z;
 }
 const out=[];
 for(let s=0;s<M;s++)if(B[s]>=L){
 const H=new Int16Array(M).fill(-1);H[s]=0;
 for(let i=s+1;i<M;i++)if(D[i]>=0){for(let h of G)if(i>=h&&H[i-h]>=0)H[i]=Math.max(H[i],1+H[i-h]);}
 const A=Array.from({length:d+1},()=>Array(M).fill(0n));A[0][s]=1n;
 for(let i=s+1;i<M;i++)if(H[i]>=0&&H[i]+B[i]>=L)for(let j=0;j<=d;j++){
  let z=0n;for(const h of G){let k=i-h;if(k>=s&&H[k]>=0){const u=j-(H[i]-H[k]-1);if(u>=0)z+=A[u][k];}}
  A[j][i]=z;
 }
 const tot=C[B[s]-L][s],core=[],union=[];if(tot<=0n)throw Error("start");
 for(let i=s;i<M;i++)if(H[i]>=0&&B[i]>=0&&H[i]+B[i]>=L){
  let t=H[i]+B[i]-L,v=0n;
  for(let j=0;j<=t;j++)v+=A[j][i]*C[t-j][i];
  if(v)union.push(2*(i-s));if(v===tot)core.push(2*(i-s));if(v>tot)throw Error("overcount");
 }
 out.push({R,s:s+cut,core,total:String(tot),union:union.length});
 }
 return out;
}
const R=[[8,8,6,9,16,16,29,30,27,17,57,41],[12,15,12,12,25,13,20,20,41,51,30,28]];
function exactAllowed(R,start,L,p){
 const s=start-cut;
 scan(R);
 const B=new Int16Array(M).fill(-1);
 for(let i=M-1;i>=s;i--)if(D[i]>=0){let a=0;for(const h of G)if(i+h<M&&B[i+h]>=0)a=Math.max(a,B[i+h]+1);B[i]=a;}
 const W=(1n<<BigInt(p))-1n,d=B[s]-L;
 if(d<0)throw Error("unreachable");
 const S=Array.from({length:d+1},()=>Array(M).fill(0n));
 for(let i=M-1;i>=s;i--)if(B[i]>=0){
  let r=(p-2*(i-s)%p)%p,W0=W^(1n<<BigInt(r));
  for(let j=0;j<=d;j++){
   if(j>=B[i]){S[j][i]=W0;continue;}
   let z=0n;
   for(let h of G)if(i+h<M&&B[i+h]>=0){const m=j-(B[i]-B[i+h]-1);if(m>=0)z|=S[m][i+h];}
   S[j][i]=z&W0;
  }
 }
 const v=S[d][s];return Uint8Array.from({length:p},(_,j)=>Number(v>>BigInt(j)&1n));
}

const ps=[2,3,5,7,11,13,...Q.slice(0,12)], W=[67,71,73,79,83,89,97,101,103,107,109,113];
const tail=[];for(let p=127;p<=499;p+=2)if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d))tail.push(p);
const mod=(x,p)=>(x%p+p)%p, inv=(x,p)=>{for(let i=1;i<p;i++)if(i*x%p===1)return i;throw Error("inverse");};
function route({R,s,core},L){
 let m=1n,b=0n;
 for(let i=0;i<ps.length;i++){const p=ps[i],P=BigInt(p), a=p===2?1:i<=5?mod(2*s+1,p):mod(2*(s-R[i-6]),p);b+=m*BigInt(mod((a-Number(b%P))*inv(Number(m%P),p),p));m*=P;}
 const allowed=p=>{if(core.length<200&&W.includes(p))return exactAllowed(R,s,264,p);const g=new Uint8Array(p).fill(1);for(const c of core)g[mod(-c,p)]=0;return g;};
 const G=W.map(p=>({p,B:BigInt(p),g:allowed(p)})).sort((a,b)=>a.g.reduce((s,x)=>s+x,0)/a.p-b.g.reduce((s,x)=>s+x,0)/b.p);
 let moduli=[m];for(let x of G){x.u=inv(Number(m%x.B),x.p);m*=x.B;moduli.push(m);
  x.steps=Array.from({length:x.p},(_,t)=>Array.from({length:x.p},(_,r)=>r).filter(r=>x.g[(r*Number(moduli[moduli.length-2]%x.B)+t)%x.p]).map(BigInt));}
 const D=tail.map(p=>[p,BigInt(p),allowed(p)]);if(m<=L)throw Error("short period");
 let c=0,last=0,bad=[];
 function go(j,x){
  if(j===G.length){c++;let h=D.find(([p,P,a])=>!a[Number(x%P)]);if(!h){bad.push(String(x));}else last=Math.max(last,h[0]);return;}
  const y=G[j],ts=y.steps[Number(x%y.B)];
  for(const t of ts){let z=x+t*moduli[j];if(z>L)break;go(j+1,z);}
 }
 go(0,b);return {s,c,last,bad};
}

if(rows.length!==1||rows[0].winners.length!==6||rows[0].winners.map(w=>w.max).sort((a,b)=>a-b).join()!=="264,264,264,264,266,266")throw Error("threshold 264 phases");
const data=rows[0].winners.flatMap(w=>catalog(w.R,264)), out=data.map(w=>route(w,10n**42n));
if(data.length!==16||out.reduce((s,v)=>s+v.c,0)!==1330510||Math.max(...out.map(v=>v.last))!==181||out.some(v=>v.bad.length))throw Error("264 audit");
const H=499+264*18,C0=new Uint8Array(H+1);
for(let p=2;p*p<=H;p++)if(!C0[p])for(let j=p*p;j<=H;j+=p)C0[j]=1;
let last=2,n=0,s0=0,max=0;
for(let p=3;p<=H;p++)if(!C0[p]){if(G.includes((p-last)/2)){if(!n)s0=last;n++;if(s0<=499)max=Math.max(max,n);}else n=0;last=p;}
if(max!==8)throw Error("small starts");
console.log(out);
```
