# Odd cap-nine actual ceiling at most 264 through 10^46

[Euler's compulsory-mark audit](https://github.com/eliottcassidy2000/math/blob/ba7518d266b3fd5511750d8630625d4e088dd922/research/euler-gilbreath-cap-nine-266-excluded-through-1e46.md) excluded actual 266-gap runs at this height. A **one-slack** count excludes 265 too. Thus any run of consecutive primes with gaps in {2,6,10,14,18} and start at most 10^46 has **at most 264 gaps**. The all-height [sharp admissible ceiling](https://github.com/eliottcassidy2000/math/blob/0ef278725848fd537946d54ad2b1b8aef0e07b72/research/gilbreath-odd-cap-nine-sharp-admissible-ceiling-266.md) is still 266.

The through-61 scan admits only the two already known phases at threshold 265: each actually has height 266. But tracing exact length 265 leaves **seven** starts across these phases rather than two. Their compulsory sets have 222 or 223 marks. The CRT audit has 2,134,851 candidate starts under 10^46; every one is hit by a prime at most 167 on a compulsory mark.

| Local half-index start | Compulsory marks | CRT candidates | Largest first rejecting prime |
| ---: | ---: | ---: | ---: |
| 7599 | 222 | 344183 | 167 |
| 7604 | 223 | 275283 | 163 |
| 7610 | 223 | 275283 | 163 |
| 6005 | 222 | 275603 | 163 |
| 6014 | 223 | 275603 | 163 |
| 6018 | 223 | 344448 | 163 |
| 6020 | 223 | 344448 | 163 |

## Count exact-length paths with slack, without listing them

For a fixed viable start s, use F(v)=longest length from s to v and B(v)=longest length from v to any end. Store path counts to and from v at each deficit from these heights. The deficits along an edge propagate by the [slack transfer](https://github.com/eliottcassidy2000/math/blob/81eb2796f7577986fa611aa8570220a0120b33f1/research/gilbreath-cap-nine-wheel-slack-phase-transfer.md): an edge u→v costs F(v)−F(u)−1 in the forward direction and B(u)−B(v)−1 in reverse, both nonnegative. For an exact target L, join the two tables at v using deficit pairs whose sum is F(v)+B(v)−L. This counts precisely the L-paths through v, with no duplication, because each such path splits uniquely at its visit to v. A site is compulsory iff the sum equals the total path count from s. The largest possible deficit is only the parent maximum minus L, here one. This is why exact-length counting is feasible even when the number of paths is of order 10¹³ and the shortest/longest stencil differs by only one step.

The CRT fixes the actual start residue at each prime through 61 as in Euler's note. Each later prime discards the residues that hit any compulsory mark. Sorting those joins changes performance, not the result. The small-start check covers ≤499, above every prime used by the final test, to avoid confusing a mark equal to a guard prime with a composite mark.

## Standalone replay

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
 let best=265,winners=[],tested=Array(depth).fill(0);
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
if(rows.length!==1||rows[0].winners.map(w=>w.R.join()).join("|")!==R.map(w=>w.join()).join("|"))throw Error("threshold 265 phases");
const ps=[2,3,5,7,11,13,...Q.slice(0,12)], W=[67,71,73,79,83,89,97,101,103,107,109,113];
const tail=[];for(let p=127;p<=499;p+=2)if(Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d))tail.push(p);
const mod=(x,p)=>(x%p+p)%p, inv=(x,p)=>{for(let i=1;i<p;i++)if(i*x%p===1)return i;throw Error("inverse");};
function route({R,s,core},L){
 let m=1n,b=0n;
 for(let i=0;i<ps.length;i++){const p=ps[i],P=BigInt(p), a=p===2?1:i<=5?mod(2*s+1,p):mod(2*(s-R[i-6]),p);b+=m*BigInt(mod((a-Number(b%P))*inv(Number(m%P),p),p));m*=P;}
 const allowed=p=>{const g=new Uint8Array(p).fill(1);for(const c of core)g[mod(-c,p)]=0;return g;};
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

const data=R.flatMap(w=>catalog(w,265)), audit=data.map(w=>route(w,10n**46n));
if(data.length!==7||audit.reduce((s,x)=>s+x.c,0)!==2134851||Math.max(...audit.map(x=>x.last))!==167||audit.some(x=>x.bad.length))throw Error("audit");
const H=499+265*18,isComposite=new Uint8Array(H+1);
for(let p=2;p*p<=H;p++)if(!isComposite[p])for(let j=p*p;j<=H;j+=p)isComposite[j]=1;
let last=2,L0=0,s0=0,top=0;for(let p=3;p<=H;p++)if(!isComposite[p]){
 if(G.includes((p-last)/2)){if(!L0)s0=last;L0++;if(s0<=499)top=Math.max(top,L0);}else L0=0;last=p;
}
if(top>=265)throw Error("small starts");
console.log(data.map(x=>({...x,core:x.core.length})),audit);
```
