# The nonlinear clock puncture has exactly 33,177,600 perfect completions

[Cauchy counted the completions of the affine puncture](cauchy_antipodal_clock_affine_puncture_all_perfect_completions_20261212.md). For the other [13-digit clock puncture](ramanujan_antipodal_clock_perfect_puncture_graph_xor_completion_20261212.md), of affine rank 12, the exact numbers are:

    admissible first-bit functions             2,232,036
    first-bit functions that can be completed    842,724
    ordered two-bit perfect completions       33,177,600
    ordered completions with both bits affine      1,152

Functions are on the 2,048 clock classes. Complementing a bit and swapping the two appended bits are not factored out. As before, no physical fourteenth digit exists for this prefix. These are counts in an abstract completion model, not independent noisy queries, and they do not settle the global physical 15-versus-16 question.

## The signed ternary quotient

Use physical positions 16,47,8,144,116,42,306,374,372,44,52,6,14 in that order and the same zero-based numbering as in the puncture note. In its 13-cube the 2,048 projected words induce a matching, and each of the remaining 6,144 cube vertices has a quartet of neighbors in the puncture. A first sign needs sum zero on each matched pair and each quartet. Two signs give a perfect completion exactly if their joint labels are complementary on the matching and all different on every quartet.

Construct the row matrix H over F_3 with a one at each member of each matched pair and quartet. Every allowable first sign is a full-support vector in ker H. Conversely, vectors of ker H with entries in {1,-1} lift to honest signs satisfying the integer pair and quartet equations: the sums are even, have magnitude at most four, and cannot be a nonzero multiple of three.

Compute the coordinate linear forms of ker H from a row echelon matrix. The rank of H is 2,018. None of the coordinate forms is zero, and there are exactly 64 forms up to sign, each occurring on 32 projected words. Therefore for either allowed sign the complete assignment is determined by 64 signs, with fixed negations. For the joint two-bit label, negative occurrences XOR both bits with one (equivalently XOR the integer label with 3). These are forced identifications, not trial symmetries of a search tree.

In this quotient every matched pair is a single class with opposite signs. The exterior constraints project to 48 distinct signed quartets (identify a quartet with reversal of all four signs). Their incidence graph has two connected components with 32 classes and 24 quartets each. Enforcing integer 2+2 splits on the signed quartets suffices for a first bit; enforcing four distinct signed labels suffices for both bits. No residual F_3 relation needs to be imposed: a lifted assignment satisfying these constraints already satisfies every original row and the full perfect-cover rule.

## Exact counts

For either component the first-bit count is 1,494, of which 918 occur in a perfect completion. The ordered two-bit count is 5,760 per component. The components combine independently, giving the three squares above. For the first count, fixing one sign halves the count by translation, and the binary search propagates any forced 2+2 splits. For two bits, fixing one label to zero divides the count by four. All-different constraints translate to six pairwise inequalities of the form color_i != color_j XOR s per signed quartet, with s equal to 0 or 3. The search propagates singleton domains and branches over the surviving values. It records the distinct first-bit functions from the two-bit solutions and restores the two possible first-bit complement values. The two fixed-root four-color searches visit 3,010 and 3,022 states respectively.

The affine count is also exact. The earlier witness lists 576 unordered pairs of parity masks. The affine annihilator of this rank-12 projection has size two, so each fixed pair of distinct linear traces up to constants comes from four mask pairs. Multiply by two for order and by four for the two appended offsets: 576/4 * 2 * 4 = 1,152. The affine puncture has more than ninety times as many perfect completions, while neither prefix gains even one physical digit. Here the two independent factors came from a signed congruence quotient, not from an affine check matrix.

## Replay

No floating point linear algebra is needed. Generate the literal clock columns, find the mod-three expressions, reduce the original quartet constraints, and enumerate both components. Coordinate complements during packet generation merely translate the 13-cube and preserve every count.

```js
const packetWords=(d,A)=>{const mask=(1<<d)-1,rot=x=>((x<<1)&mask)|(((x>>(d-1))^1)&1), seen=new Set(),tab=new Map(),out=[];
function mul(a,b){const c=Array(d).fill(0);for(let i=0;i<d;i++)for(let j=0;j<d;j++)c[(i+j)%d]+=(i+j>=d?-1:1)*a[i]*b[j];return c.map(x=>x&3);}
function divpi(c){const b0=(c[0]-c.slice(1).reduce((a,b)=>a+b,0))/2;const b=[b0];for(let i=1;i<d;i++)b[i]=b[i-1]+c[i];return b;}
let max=0,ans=[];
for(let u=0;u<=mask;u++){if(seen.has(u))continue;let v=u;do{seen.add(v);v=rot(v);}while(v!==u);
const p=Array.from({length:d},(_,i)=>1-2*(u>>i&1)), a=p.map((x,i)=>(x-(i?p[i-1]:-p[d-1]))/2),t=Array(d).fill(0);a.forEach((x,i)=>{const j=(2*d-A*i%(2*d))%(2*d);t[j%d]=j>=d?-x:x});let z=t,s="";for(let k=0;k<A;k++)z=mul(z,a);
for(let j=0;j<2*d;j++){const b=z.reduce((a,b)=>a+b,0)&1;s+=b;z[0]-=b;z=divpi(z).map(x=>x&3);}
out.push(s); }return out;};

const physical=[16,47,8,144,116,42,306,374,372,44,52,6,14];
const pack=new Map(physical.map(p=>[p>>>5,null]));
for(const e of pack.keys())pack.set(e,packetWords(16,2*e+1));
const A=physical.map(p=>{
 const w=pack.get(p>>>5), k=p&31, a=Array(64).fill(0);
 for(let i=0;i<2048;i++)if(w[i][k]!==w[0][k])a[i>>>5]|=1<<(i&31);
 return a;
});
const R=physical.map(p=>[p]);
function punctured(phys){
 const S=phys.map(j=>A[R.findIndex(a=>a.includes(j))]),n=S.length,N=1<<n,M=new Int32Array(N).fill(-1);
 for(let i=0;i<2048;i++){
  let v=0;S.forEach((s,j)=>v|=((s[i>>>5]>>>(i&31))&1)<<j);
  if(M[v]>=0)throw Error("noninjective"); M[v]=i;
 }
 const equations=[],quartets=[],match=[];
 for(let x=0;x<N;x++){
  const ns=Array.from({length:n},(_,i)=>M[x^(1<<i)]).filter(j=>j>=0);
  if(M[x]>=0){
   if(ns.length!==1)throw Error("matching");
   if(M[x]<ns[0])match.push([M[x],ns[0]]);
  } else{
   if(ns.length!==4)throw Error("quartet");
   quartets.push(ns);
  }
 }
 const E=Array.from({length:2048});let rank3=0;
 for(const ns of [...match,...quartets]){
  const a=new Uint8Array(2048);ns.forEach(i=>a[i]=1);
  for(let j=0;j<2048;j++)if(a[j]){
   const b=E[j],u=a[j];
   if(!b){if(u===2)for(let k=j;k<2048;k++)a[k]=a[k]*2%3;E[j]=a;rank3++;break;}
   for(let k=j;k<2048;k++)a[k]=(a[k]+(3-u)*b[k])%3;
  }
 }
 return {rank3,E,match,quartets};
}

function quotient(phys){
 const {E,match,quartets,rank3}=punctured(phys);
 const V=2048, free=Array.from({length:V},(_,i)=>i).filter(i=>!E[i]),d=free.length, fi=new Map(free.map((x,i)=>[x,i]));
 const F=Array.from({length:V},()=>new Int8Array(d));
 for(let i=V-1;i>=0;i--){
  if(!E[i]){F[i][fi.get(i)]=1;continue;}
  for(let j=i+1;j<V;j++)if(E[i][j]){const u=3-E[i][j];for(let k=0;k<d;k++)F[i][k]=(F[i][k]+u*F[j][k])%3;}
 }
 const cl=new Map(), labels=[];
 for(const f of F){
  const p=f.findIndex(x=>x),s=f[p];
  if(p<0)throw Error("forced zero");
  const b=Array.from(f,x=>(x*s)%3),k=b.join("");
  if(!cl.has(k))cl.set(k,cl.size);
  labels.push(2*cl.get(k)+(s===2?1:0));
 }
 if(match.some(([x,y])=>(labels[x]^labels[y])!==1))throw Error("matching quotient");
 const Q=new Map();
 for(const q of quartets){
  let x=q.map(i=>labels[i]).sort((a,b)=>a-b);
  let y=x.map(j=>j^1).sort((a,b)=>a-b);
  if(y.join(",")<x.join(","))x=y;
  Q.set(x.join(","),x);
 }
 const adj=Array.from({length:cl.size},()=>new Set()),classes=Array(cl.size).fill(0);
 labels.forEach(x=>classes[x>>1]++);
 const repeated={};
 for(const q of Q.values()){
  const U=[...new Set(q.map(j=>j>>1))];
  repeated[U.length]=(repeated[U.length]??0)+1;
  for(const i of U)for(const j of U)adj[i].add(j);
 }
 const seen=new Set(),components=[];
 for(let i=0;i<cl.size;i++)if(!seen.has(i)){
  const s=[i];seen.add(i);for(let k=0;k<s.length;k++)for(const n of adj[s[k]])if(!seen.has(n)){s.push(n);seen.add(n);}
  components.push(s);
 }
 return {rank3,classes,components,repeated,Q:[...Q.values()]};
}
function count(h){
 const summaries=[];
 for(const variables of h.components){
  const idx=new Map(variables.map((x,i)=>[x,i])),n=variables.length;
  const con=Array.from({length:n},()=>new Map());
  let qcount=0;
  for(const q of h.Q)if(idx.has(q[0]>>1)){
   qcount++;
   for(let k=0;k<4;k++)for(let l=0;l<k;l++){
    const a=q[k],b=q[l],i=idx.get(a>>1),j=idx.get(b>>1),s=(a^b)&1;
    con[i].set(j,(con[i].get(j)??0)|(1<<s));con[j].set(i,(con[j].get(i)??0)|(1<<s));
   }
  }
  const edges=con.map(M=>[...M]);
  let nodes=0;const first=new Set();
  const pc=n=>((n&1)+((n>>1)&1)+((n>>2)&1)+((n>>3)&1));
  function recursive(D){
   nodes++;
   const U=[];for(let i=0;i<n;i++)if(pc(D[i])===1)U.push(i);
   const seen=new Uint8Array(n);
   for(let k=0;k<U.length;k++){
    const i=U[k];if(seen[i])continue;seen[i]=1;
    const d=D[i],comp=((d&1)<<3)|((d&2)<<1)|((d&4)>>1)|((d&8)>>3);
    for(const [j,r] of edges[i]){
     const w=D[j]&~((r&1?d:0)|(r&2?comp:0));
     if(!w)return 0n;
     if(w!==D[j]){D[j]=w;if(pc(w)===1)U.push(j);}
    }
   }
   let j=-1,b=Infinity;
   for(let i=0;i<n;i++)if(pc(D[i])>1){
    const w=64*pc(D[i])-edges[i].reduce((s,[k])=>s+(pc(D[k])>1),0);
    if(w<b){b=w;j=i;}
   }
   if(j<0){first.add(D.reduce((s,x,i)=>s|((x===2||x===8?1:0)<<i),0));return 1n;}
   let sum=0n;
   for(let h=D[j];h;h&=h-1){const E=D.slice();E[j]=h&-h;sum+=recursive(E);}
   return sum;
  }
  const D=new Uint8Array(n).fill(15);D[0]=1;const c=4n*recursive(D);
  const qc=h.Q.filter(q=>idx.has(q[0]>>1)).map(q=>q.map(i=>2*idx.get(i>>1)+(i&1)));
  function one(D){
   for(let changed=true;changed;){
    changed=false;
    for(const q of qc){
     let wt=0,unset=0;for(const x of q){const v=D[x>>1];if(v===-1)unset++;else wt+=v^(x&1);}
     if(wt>2||wt+unset<2)return 0n;
     if(unset&&(wt===2||wt+unset===2))for(const x of q)if(D[x>>1]===-1){D[x>>1]=(wt===2?0:1)^(x&1);changed=true;}
    }
   }
   let k=-1,high=-1;
   for(let i=0;i<n;i++)if(D[i]===-1){let w=0;for(const q of qc)if(q.some(x=>(x>>1)===i))w+=1<<(4-q.filter(x=>D[x>>1]===-1).length);if(w>high){k=i;high=w;}}
   if(k<0)return 1n;
   const E=D.slice();D[k]=0;E[k]=1;return one(D)+one(E);
  }
  const U=new Int8Array(n).fill(-1);U[0]=0;const admissible=2n*one(U);
  summaries.push({n,qcount,nodes,c:String(c),first:String(admissible),extendibleFirst:2*first.size});
 }
 return {summaries,total:String(summaries.reduce((s,x)=>s*BigInt(x.c),1n))};
}
const h=quotient(physical),r=count(h);
if(h.rank3!==2018||h.classes.length!==64||h.classes.some(i=>i!==32)||
 h.Q.length!==48||r.summaries.length!==2||r.summaries.some(x=>x.n!==32||x.qcount!==24||
   x.c!=="5760"||x.first!=="1494"||x.extendibleFirst!==918)||r.total!=="33177600")
 throw Error("census");
console.log(r);
```
