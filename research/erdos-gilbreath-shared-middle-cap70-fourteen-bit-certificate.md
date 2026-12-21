# The shared-middle cap-70 certificate: eleven exact gaps and fourteen other bits

The [82-bit partial-patch certificate](erdos-gilbreath-cap70-exception-patches-37-exact-gaps.md) can use the same raw indexed parity, same eleven exact spikes and same 127,449 external prime-witness jumps, with only **14** additional binary digits. With all other magnitudes unknown in their permitted range, every completion has normalized difference row six bounded by 70. This is a finite certificate, not a universal prime-gap bound or an assertion of Gilbreath.

## Exact upper bound for a two-fold join

For independent finite nonempty sets A,B,C of integers, put M_A(b)=max(|min A−b|,|max A−b|), and d_A(b)=min_{a∈A}|a−b|. The maximum of the two-fold apex ||a−b|−|b−c|| is exactly
```
max over b in {min B,max B} of max(M_A(b)−d_C(b), M_C(b)−d_A(b)).
```

For the first signed difference, fix a,c. The function |a−b|−|c−b| is monotone in b: constant outside the interval between a and c and affine between them. Thus one of the two extreme b's attains the maximum, and for a fixed b the other two variables optimize separately. The other sign is the same with a and c exchanged. This proof works for sparse sets as well as intervals. At higher rows, parent domains need not be independent: replacing their joint language by the product gives a sound upper bound, not necessarily an attainable value. Unlike the ordinary one-fold interval bound applied twice, this rule uses the **same middle value** in both differences. It is a small analytic analogue of the [exact language gluing at a cut](gilbreath-single-vertex-language-cut-exact-dynamic-factorization.md), not a replacement for the full correlated language.

Use the one-step parity interval bounds at every step and intersect the upper endpoint with the bound obtained by looking back two rows. For the raw domains use exact distance to the parity-and-bit set, not its convex hull. For higher rows use distance to the parity interval, an overapproximation. All cells retain their known parity. An unresolved cone is split into two Cartesian boxes by bisecting the largest remaining raw domain; their union is the parent box. Eleven spikes have disjoint length-13 patches. Every depth-six cone containing a spike is one of seven tested cones in its patch; cones containing none are bounded by the raw cap and the elementary inequality |x−y|≤max(x,y) for nonnegative inputs.

## The bank

Indices are zero-based from prime 3. The exact spikes are the same as in the linked 82-bit certificate. Each other observation is offset/binary-weight=bit; counts on the right include the seven initial boxes per patch. Only the first patch needs a split.
```
149687: -3/8=1 1/2=1       // 5651 boxes
325850: -1/16=1 1/2=1       // 7 boxes
415067: (none)       // 7 boxes
491235: 2/8=1       // 7 boxes
566212: -1/4=1 2/4=1       // 7 boxes
685901: (none)       // 7 boxes
733586: -1/2=1 -1/4=1 1/2=1       // 7 boxes
786920: (none)       // 7 boxes
887311: -2/8=1 2/8=1       // 7 boxes
925060: (none)       // 7 boxes
983013: -1/4=1 1/16=1       // 7 boxes
```
The verification visits 5,721 boxes, with 5,651 in the first patch. The bank is constructive; there is no minimum claim. It strictly improves the higher-bit count with the other observation types held fixed. Prime jumps certify the outside magnitude cap, not the supplied gap ranks, indexed parity or bits.

## Complete JavaScript replay

```js
const fold = x=>{for(let l=x.length-1;l;l--)for(let j=0;j<l;j++)x[j]=Math.abs(x[j]-x[j+1]);return x[0];};
function verify(P,bank,budget=25000){
  const {a}=P;
  const D=a.map((x,i)=>i===6?[x]:Array.from({length:70},(_,j)=>j+1).filter(y=>!((x^y)&1)&&bank.every(([k,w,v])=>k!==i-6||!!(y&w)==!!v)));
  let nodes=0;
  for(let i=0;i<7;i++){
    const d=D.slice(i,i+7), l=d.map(()=>0),r=d.map(x=>x.length-1);
    const rec=()=>{
      if(++nodes>budget)return -1;
      let prev=[];const L=d.map((x,k)=>x[l[k]]),R=d.map((x,k)=>x[r[k]]);
      if(fold(L.slice())>70 || fold(R.slice())>70)return 0;
      for(let n=6;n;n--){
      const hi=[];
      if(n>=2) for(let k=0;k<n-1;k++){
        const dist=(b,x)=>n===6 ? d[x].slice(l[x],r[x]+1).reduce((z,y)=>Math.min(z,Math.abs(b-y)),Infinity) : b<L[x]?L[x]-b:b>R[x]?b-R[x]:((b^L[x])&1);
        let h=0;
        for(const b of [L[k+1],R[k+1]]){
          h=Math.max(h, Math.max(Math.abs(b-L[k]),Math.abs(b-R[k]))-dist(b,k+2),Math.max(Math.abs(b-L[k+2]),Math.abs(b-R[k+2]))-dist(b,k));
        }
        hi[k]=h;
      }
      for(let k=0;k<n;k++){
        const p=(L[k]+L[k+1])&1;
        const v=Math.max(p,L[k]-R[k+1],L[k+1]-R[k]);
        R[k]=Math.max(R[k]-L[k+1],R[k+1]-L[k]);L[k]=v;
      }
      if(n<6)for(let k=0;k<n;k++)R[k]=Math.min(R[k],prev[k]);
      prev=hi;}

      if(R[0]<=70)return 1;
      let j=0; for(let k=1;k<7;k++)if(r[k]-l[k]>r[j]-l[j])j=k;
      if(l[j]===r[j])throw Error("inconsistent");
      const u=r[j],v=l[j],m=(u+v)>>1;
      r[j]=m; const left=rec();r[j]=u;if(left!==1)return left;
      l[j]=m+1; const right=rec();l[j]=v;return right;
    };
    const result=rec(); if(result!==1)return {result,nodes,cone:i};
  }
  return {result:1,nodes};
}

const N=16290089, C=new Uint8Array(N+1), p=[];
for(let a=2;a*a<=N;a++)if(!C[a])for(let b=a*a;b<=N;b+=a)C[b]=1;
for(let a=3;a<=N;a+=2)if(!C[a])p.push(a);
const g=p.slice(1).map((x,i)=>(x-p[i])/2);
const I=g.flatMap((x,i)=>x>70?[i]:[]);
const B=[[[-3,8,1],[1,2,1]],[[-1,16,1],[1,2,1]],[],[[2,8,1]],[[-1,4,1],[2,4,1]],[],[[-1,2,1],[-1,4,1],[1,2,1]],[],[[-2,8,1],[2,8,1]],[],[[-1,4,1],[1,16,1]]];
if(I.join(",")!=="149687,325850,415067,491235,566212,685901,733586,786920,887311,925060,983013" || g.length!==1048576)throw Error("panel");
let nn=0,jumps=0,j=0;
for(const stop of [...I,g.length]){
  while(j<stop){
    let k=j+1;
    while(k<stop && p[k+1]-p[j]<=140)k++;
    if(p[k]-p[j]>140)throw Error("witness");
    j=k;jumps++;
  }
  j=stop+1;
}
for(let k=0;k<I.length;k++){
  const a=g.slice(I[k]-6,I[k]+7), bank=B[k];
  for(const [o,w,v] of bank)if(+!!(a[o+6]&w)!==v)throw Error("observation");
  const r=verify({a},bank);
  if(r.result!==1)throw Error("unverified");
  nn+=r.nodes;
}
if(nn!==5721||jumps!==127449||B.flat().length!==14)throw Error("totals");
console.log({nn,jumps,bits:B.flat().length});

```

## Sharpness in the Cartesian patch observation model

The 14 is **minimal** for nonadaptive reads of individual top half-gap binary digits, in the following explicit model. The eleven spikes are known exactly; we know the parity at every slot, and every other raw slot ranges independently over positive integers at most 70. We use no additional rank/endpoint-sum/wheel constraints. Bits with weights above 64 are constant and parity is already given. This does not rule out fewer measurements if a measurement can ask a different question, or if prime arithmetic constrains the joint language.

The disjoint patches have minimum budgets, in the table's order, of `2,2,0,1,2,0,3,0,2,0,2`. To prove the lower bound, scan every bank of one fewer bit in each positive-budget patch (monotonicity handles smaller banks). For each bank, one incompatible depth-six cone suffices. Try all endpoint vectors of each seven-input cone after imposing the bits. Of the 2,917 banks, 2,907 fail there. The remaining ten banks, all at index 733586, are excluded by the explicit interior cone witnesses below. One cone assignment extends freely to the other six slots of the patch since the input model is a product. A bit outside the patch thus cannot help against its witnesses.

### Three-row join closes all patches without subdivision

A second way to verify the same upper bank needs only the 77 initial cone boxes. For raw values a,b,c,d fix the two shared middle values b,c and set v=|b−c|. The third-row value is the absolute difference between `||a−b|−v|` and `||d−c|−v|`. The two boundary sides now optimize independently. For the first side its minimum over a∈A is min(d_A(b−v),d_A(b+v)), using the distance to the two reflected targets. Its maximum is the larger distance from v to the minimum and maximum of |a−b|. Apply the same rule to the right side, then maximize the two signed differences over b,c in their menus. This is exact on product domains and gives a safe upper bound on general correlated inputs. Use it looking back three rows at depths three and six, along with the earlier two-row join at every depth. The replay below is an alternative to the first replay, and does not need its subdivision.

```js
const fold = x=>{for(let l=x.length-1;l;l--)for(let j=0;j<l;j++)x[j]=Math.abs(x[j]-x[j+1]);return x[0];};
function verify(P,bank,budget=25000){
  const {a}=P;
  const D=a.map((x,i)=>i===6?[x]:Array.from({length:70},(_,j)=>j+1).filter(y=>!((x^y)&1)&&bank.every(([k,w,v])=>k!==i-6||!!(y&w)==!!v)));
  let nodes=0;
  for(let i=0;i<7;i++){
    const d=D.slice(i,i+7), l=d.map(()=>0),r=d.map(x=>x.length-1);
    const rec=()=>{
      if(++nodes>budget)return -1;
      let prev=[],prev3=[];const L=d.map((x,k)=>x[l[k]]),R=d.map((x,k)=>x[r[k]]);
      if(fold(L.slice())>70 || fold(R.slice())>70)return 0;
      for(let n=6;n;n--){
      const hi=[],hh=[];
      if(n>=3&&n%3===0) for(let k=0;k<n-2;k++){
        const dist=(b,x)=>{
          if(n!==6) return b<L[x]?L[x]-b:b>R[x]?b-R[x]:((b^L[x])&1);
          let i=l[x],j=r[x];const s=d[x];
          while(i<j){const m=(i+j)>>1;if(s[m]<b)i=m+1;else j=m;}
          return Math.min(Math.abs(s[i]-b),i>l[x]?Math.abs(s[i-1]-b):Infinity);
        };
        const ctr=x=>n===6?d[x].slice(l[x],r[x]+1):Array.from({length:1+((R[x]-L[x])>>1)},(_,i)=>L[x]+2*i);
        const max=(b,v,x)=>Math.max(Math.abs(dist(b,x)-v),Math.abs(Math.max(Math.abs(b-L[x]),Math.abs(b-R[x]))-v));
        const min=(b,v,x)=>Math.min(dist(b-v,x),dist(b+v,x));
        let h=0;
        for(const b of ctr(k+1))for(const c of ctr(k+2)){
          const v=Math.abs(b-c);
          h=Math.max(h,max(b,v,k)-min(c,v,k+3),max(c,v,k+3)-min(b,v,k));
        }
        hh[k]=h;
      }
      if(n>=2) for(let k=0;k<n-1;k++){
        const dist=(b,x)=>n===6 ? d[x].slice(l[x],r[x]+1).reduce((z,y)=>Math.min(z,Math.abs(b-y)),Infinity) : b<L[x]?L[x]-b:b>R[x]?b-R[x]:((b^L[x])&1);
        let h=0;
        for(const b of [L[k+1],R[k+1]]){
          h=Math.max(h, Math.max(Math.abs(b-L[k]),Math.abs(b-R[k]))-dist(b,k+2),Math.max(Math.abs(b-L[k+2]),Math.abs(b-R[k+2]))-dist(b,k));
        }
        hi[k]=h;
      }
      for(let k=0;k<n;k++){
        const p=(L[k]+L[k+1])&1;
        const v=Math.max(p,L[k]-R[k+1],L[k+1]-R[k]);
        R[k]=Math.max(R[k]-L[k+1],R[k+1]-L[k]);L[k]=v;
      }
      if(n<6)for(let k=0;k<n;k++)R[k]=Math.min(R[k],prev[k]);
      prev=hi; if(n%3===1)for(let k=0;k<n;k++)R[k]=Math.min(R[k],prev3[k]); if(n%3===0)prev3=hh;}

      if(R[0]<=70)return 1;
      let j=0; for(let k=1;k<7;k++)if(r[k]-l[k]>r[j]-l[j])j=k;
      if(l[j]===r[j])throw Error("inconsistent");
      const u=r[j],v=l[j],m=(u+v)>>1;
      r[j]=m; const left=rec();r[j]=u;if(left!==1)return left;
      l[j]=m+1; const right=rec();l[j]=v;return right;
    };
    const result=rec(); if(result!==1)return {result,nodes,cone:i};
  }
  return {result:1,nodes};
}

const N=16290089, C=new Uint8Array(N+1), p=[];
for(let a=2;a*a<=N;a++)if(!C[a])for(let b=a*a;b<=N;b+=a)C[b]=1;
for(let a=3;a<=N;a+=2)if(!C[a])p.push(a);
const g=p.slice(1).map((x,i)=>(x-p[i])/2);
const I=g.flatMap((x,i)=>x>70?[i]:[]);
const B=[[[-3,8,1],[1,2,1]],[[-1,16,1],[1,2,1]],[],[[2,8,1]],[[-1,4,1],[2,4,1]],[],[[-1,2,1],[-1,4,1],[1,2,1]],[],[[-2,8,1],[2,8,1]],[],[[-1,4,1],[1,16,1]]];
if(I.join(",")!=="149687,325850,415067,491235,566212,685901,733586,786920,887311,925060,983013" || g.length!==1048576)throw Error("panel");
let nn=0,jumps=0,j=0;
for(const stop of [...I,g.length]){
  while(j<stop){
    let k=j+1;
    while(k<stop && p[k+1]-p[j]<=140)k++;
    if(p[k]-p[j]>140)throw Error("witness");
    j=k;jumps++;
  }
  j=stop+1;
}
for(let k=0;k<I.length;k++){
  const a=g.slice(I[k]-6,I[k]+7), bank=B[k];
  for(const [o,w,v] of bank)if(+!!(a[o+6]&w)!==v)throw Error("observation");
  const r=verify({a},bank);
  if(r.result!==1)throw Error("unverified");
  nn+=r.nodes;
}
if(nn!==77||jumps!==127449||B.flat().length!==14)throw Error("totals");
console.log({nn,jumps,bits:B.flat().length});



function corner(P,bank){
const D=P.a.map((x,i)=>i===6?[x]:Array.from({length:70},(_,j)=>j+1).filter(y=>!((x^y)&1)&&bank.every(([k,w,v])=>k!==i-6||!!(y&w)==!!v)));
for(let i=0;i<7;i++){
 const d=D.slice(i,i+7);
 for(let mask=0;mask<128;mask++){
  const y=d.map((x,k)=>x[(mask>>k)&1?x.length-1:0]);
  if(fold(y.slice())>70)return {i,y};
 }
}
return null;
}
const key = b => JSON.stringify(b);
const remaining={"[[-3,4,1],[1,2,1]]":[0,[2,1,1,4,3,3,77]],"[[-3,4,1],[2,2,0]]":[0,[2,1,1,4,3,3,77]],"[[-3,4,1],[2,4,1]]":[0,[2,1,1,4,3,3,77]],"[[-1,2,1],[4,4,1]]":[0,[2,1,1,2,3,3,77]],"[[-1,4,1],[1,2,1]]":[4,[5,5,77,3,2,2,1]],"[[-1,4,1],[2,2,0]]":[4,[5,5,77,3,4,2,1]],"[[-1,4,1],[2,4,1]]":[4,[5,5,77,3,4,2,1]],"[[-1,4,1],[4,4,1]]":[4,[5,5,77,1,2,4,7]],"[[-1,4,1],[5,8,1]]":[4,[5,5,77,1,2,2,1]],"[[-1,4,1],[6,16,1]]":[4,[5,5,77,1,2,2,1]]};
let excluded=0;
for(let n=0;n<I.length;n++){
  const P={a:g.slice(I[n]-6,I[n]+7)}, k=B[n].length;
  if(!k)continue;
  const pool=P.a.flatMap((x,j)=>j===6?[]:[2,4,8,16,32,64].map(w=>[j-6,w,+!!(x&w)]));
  const trial=k===1?[[]]:k===2?pool.map(x=>[x]):pool.flatMap((x,i)=>pool.slice(i+1).map(y=>[x,y]));
  for(const b of trial){
    let w=corner(P,b);
    if(!w){const [i,y]=remaining[key(b)];w={i,y};}
    const {i,y}=w;
    const a=P.a.slice(i,i+7);
    if(y.length!==7 || y.some((x,t)=>x<=0 || ((x^a[t])&1) || (i+t===6?x!==P.a[6]:x>70) ||
      b.some(([o,bit,v])=>o===i+t-6 && +!!(x&bit)!==v)) ||
      fold(y.slice())<=70)throw Error("bad witness");
    excluded++;
  }
}
if(excluded!==2917)throw Error("lower-bank coverage");
console.log({excluded});

```
