# One anchor and twenty exact gaps certify the measured Gilbreath panel

On the first 8,192 half-gaps after prime 3, with the measured mod-8 colors and source cap 36, **21 additional exact reads suffice**: the prime anchor 2969 and twenty individual source half-gaps. This is an explicit upper bound, not an optimality claim. It combines the [valid 136-read optimizer](https://github.com/eliottcassidy2000/math/blob/7525946f9933e6b3107c3c713beeb3435014ec3f/research/gilbreath-exact-hybrid-prime-anchor-and-gap-certificate.md), the [sign-safe metric skip](https://github.com/eliottcassidy2000/math/blob/c5d35a01d6bf3e7a96c8c273f047a10bfdfb5d04/research/gilbreath-sign-safe-metric-skip-closes-mod-four-panel.md), and the [exact shared-middle residue diamond](https://github.com/eliottcassidy2000/math/blob/fa67d5da8ff1ff4804afcf8ad7cb7b63e6b86163/research/heraclitus-gilbreath-exact-two-level-residue-diamond.md). It does not use the withdrawn cancellation shortcut.

The anchor is after source index 425, zero based. Subtract canonical positive representatives and the residual contributions of exact reads from its anchored half-gap sum. The remaining nonnegative quotient total bounds every unread half-gap in that first block; after it use the common cap or a named exact gap. For each later cell intersect three upper bounds: the single oriented difference, the two-level outer-distance inequality rounded to the measured apex color, and the exact two-level residue maximum with both children sharing their middle value. Each is a relaxation containing the true fold, so their minimum remains a valid upper bound. The residue maximum checks signs and eligible integer endpoints; it makes no assertion that the middle cancels. Positivity is used only at the source row.

The witness was found by starting with the valid 136-read bank and trying to remove each anchor and each individual gap, propagating only the upper bounds that changed. The proof of the final witness does not rely on that search: the standalone replay below initializes the **final** incomplete source bank, then computes every bound. It certifies every later wall half-gap at most 1, with a whole binary row by depth 4,376. The measured colors still come from the fold; this neither derives them from primality nor proves the infinite conjecture.

```js
function diamond(M,r,s,t,c,d,e,Lx,Ux,Ly,Uy,Lz,Uz){
 const mod=x=>((x%M)+M)%M;
 let best=-1;
 // A sign is the direction of outer minus middle for each lower child.
 const xup=mod(r-s), xdn=mod(s-r), zup=mod(t-s), zdn=mod(s-t);
 for(const a of [-1,1]){if(mod(a*(r-s))!==c)continue;
 for(const b of [-1,1]){if(mod(b*(t-s))!==d)continue;
 let lo=Ly,hi=Uy;
 if(a>0)hi=Math.min(hi,Ux);else lo=Math.max(lo,Lx);
 if(b>0)hi=Math.min(hi,Uz);else lo=Math.max(lo,Lz);
 lo+=mod(s-lo);hi-=mod(hi-s);if(lo>hi)continue;
 for(const g of [-1,1]){
  if(mod(g*(c-d))!==e)continue;
  const cx=g*a,cz=-g*b,cy=g*(b-a);
  let tx, tz;
  if(cx>0&&a<0)tx=Ux+xdn;
  if(cx<0&&a>0)tx=Lx-xup;
  if(cz>0&&b<0)tz=Uz+zdn;
  if(cz<0&&b>0)tz=Lz-zup;
  const val=y=>{
   const x=cx>0?(a>0?Ux:Math.min(Ux,y-xdn)):(a<0?Lx:Math.max(Lx,y+xup));
   const z=cz>0?(b>0?Uz:Math.min(Uz,y-zdn)):(b<0?Lz:Math.max(Lz,y+zup));
   return cx*x+cy*y+cz*z;
  };
  best=Math.max(best,val(lo),val(hi));
  if(tx>=lo&&tx<=hi)best=Math.max(best,val(tx));
  if(tz>=lo&&tz<=hi)best=Math.max(best,val(tz));
 }
 }}
 return best;
}

const K=8192,p=[],sv=new Uint8Array(85000);
for(let v=2;p.length<K+2;v++)if(!sv[v]){p.push(v);for(let j=v*v;j<sv.length;j+=v)sv[j]=1;}
const a=Int16Array.from(p.slice(2).map((v,i)=>(v-p[i+1])/2));
const H=Math.max(...a), rows=[Uint8Array.from(a,x=>x&7)], ar=a.slice(), U=[];
for(let t=1;t<K;t++){let r=new Uint8Array(K-t);for(let i=0;i<r.length;i++){ar[i]=Math.abs(ar[i]-ar[i+1]);r[i]=ar[i]&7;}rows.push(r);}
const base=Uint8Array.from(a,x=>x%8||8),q=Uint8Array.from(a,(x,i)=>(x-base[i])/8), cap=Uint8Array.from(base,x=>Math.floor((H-x)/8));
function caps(A,B){
 let r=Uint8Array.from(a,(x,i)=>B.has(i)?x:base[i]+8*cap[i]);
 let l=0;
 for(let j of A){
  let E=0;for(let i=l;i<j;i++)if(!B.has(i))E+=q[i];
  for(let i=l;i<j;i++)if(!B.has(i))r[i]=base[i]+8*Math.min(cap[i],E);
  l=j;
 }
 return r;
}
const low=(t,i)=>t?rows[t][i]:base[i];
function gate(t,i){
 const c=rows[t][i],a=rows[t-1][i],b=rows[t-1][i+1],X=U[t-1];
 let v=Math.max(((a-b)&7)===c?X[i]-low(t-1,i+1):-100,((b-a)&7)===c?X[i+1]-low(t-1,i):-100);
 if(t>1&&v>c){
  const Y=U[t-2], R=rows[t-2];
  const d=Math.max(Y[i]-low(t-2,i+2),Y[i+2]-low(t-2,i));
  v=Math.min(v,d-((d-c)&7));
  if(v>c) v=Math.min(v,diamond(8,R[i],R[i+1],R[i+2],a,b,c,low(t-2,i),Y[i],low(t-2,i+1),Y[i+1],low(t-2,i+2),Y[i+2]));
 }
 if(v<c)throw Error(['bound',t,i,v,c]);
 return v;
}
const A=[426],B=new Set([97,152,178,187,203,215,219,257,261,272,291,295,324,325,342,365,366,373,414,1195]);
U.push(caps(A,B));let reset=-1,maxWall=0;
for(let t=1;t<K;t++){let v=new Uint8Array(K-t),max=0;for(let i=0;i<v.length;i++){v[i]=gate(t,i);max=Math.max(max,v[i]);}U.push(v);maxWall=Math.max(maxWall,v[0]);if(reset<0&&max<=1)reset=t;}
if(A.length+B.size!==21||p[A[0]+1]!==2969||maxWall!==1||reset!==4376)throw Error('certificate');
console.log({count:A.length+B.size,anchor:p[A[0]+1],maxWall,reset});
```
