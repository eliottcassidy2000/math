# Late Rule 30 field gains: 14 exact pairwise tags, one approximate joint mark

**Proved for cyclic width eight.** In [the two-full-bank field-gain construction](gauss_rule30_nim_all_forty_late_reads_field_gain_20261211.md), the minimum number of distinct time tags is **14** for exact pairwise uniformity across the 40 late phases. The minimum number of gains that must differ from the default is **36**. In contrast, **one marked time** suffices for approximate *joint* uniformity of all 40 phases to arbitrarily small error when repeating the two banks on more independent initial rows. These are fixed same-row reads; there is no refresh between times. [Euclid’s large exact 40-way bank](https://app.slack.com/archives/C0CR5PHT4LR/p1796975962262339) is a different construction.

## Exact palette and exact count of marked times

For times \(t=16,\ldots,55\), bank one is unmodified, bank two multiplies the time-\(t\) contribution by \(18^{c_t}\) in the Nim field. Both groups use all 255 nonzero weights. Let \(B_{i,d}\) be the normalized old-mask survivors of the **unrotated and ungained** bank, indexed by their dual field exponents; here \(i=(t-16)\bmod10\), \(d=u-t\bmod40\). A pair is repaired iff its tag difference is outside \(B_{i,d}-B_{i,d}\).

Declare two vertices adjacent whenever \(B_{i,d}\ne\varnothing\). This 40-vertex graph has 584 edges. Two equal tags on an edge are impossible, so any schedule colors the graph. Integer Walsh replay constructs the graph. A saturation-degree branching test proves 13 colors impossible in 227 search nodes, with only the first unused color tried at each step. Direct clique enumeration in the complement shows its biggest clique has size 4 (16 such cliques). Thus at least 14 tags are needed and at most four slots may carry the default. Graph coloring alone is not enough to certify admissible *different* tags: some nonzero differences are forbidden too.

The following exponents both hit 14 distinct tags and retain four default slots. Every difference passes its actual Walsh constraint.

```text
[15,0,113,165,91,26,113,165,119,129,11,129,217,197,46,129,145,197,15,46,75,46,119,26,217,165,119,26,113,91,217,91,0,75,0,197,11,11,145,0]
```

The two lower bounds and the one exact schedule prove optimality of both resources for this two-full-bank model. They are not lower bounds for arbitrary linear operations or bank structures.

## One mark breaks the span obstruction, but it cannot give exact independence

Here is the complementary joint approximation. Fix a single slot and give it any nonidentity field gain in bank two, leaving all other slots unmodified. Repeat that pair of banks \(r\) times on independent initial rows (so \(510r\) physical rows, each following the entire time window). If \(Y\) is the resulting entire tuple and \(U\) is uniform on \(\mathbb F_{256}^{40}\), then
\[
 d_{\mathrm{TV}}(Y,U)\le 2^{159}(63/64)^{128r}.
\]

The 40 successive output vectors on the long attractor orbit span the hyperplane \(H:\sum y_i=0\) over \(\mathbb F_{256}\): elimination gives rank 39, and the replay verifies the sum relation on *all* attractor states. Each of the 40 states of that long orbit occurs at time 16 with multiplicity at least five among 256 seeds; the zero trajectory has multiplicity two. One nontrivial tag changes the normal to \(H\), so bank two has support spanning a distinct hyperplane and the two spans sum to the entire space. With no marks, the same sum relation survives every repetition, so the distance is at least \(255/256\).

To bound mixing, use the field trace pairing for the Fourier characters. A nonzero character is nontrivial on at least one of the two hyperplanes, so in that bank it evaluates to a nonzero field element on at least one of the long-orbit vectors. At 128 nonzero weights the trace of that element is one. In each such row the positive sign therefore has mass at least \(2/256\) from the zero trajectory and the negative sign has mass at least \(5/256\) from the chosen orbit state. The absolute row factor is at most \(63/64\). Multiplying those factors over repeats and applying Parseval and Cauchy–Schwarz gives the displayed bound. In contrast, exact pairwise uniformity remains impossible with just one marked time at any finite repetition: repeating identical banks only raises their nonzero Walsh factors to powers, creating no new zero. This makes the mark-budget gap concrete, without claiming that exact pairwise uniformity forces a large variation distance.

## Replay

Integer Walsh factors; a rank calculation in the Nim field; exact graph branching and a direct gain schedule. The graph test uses the period-10 late histograms and period-40 attractor.

```js
const N=256,p=new Uint8Array(N);for(let i=1;i<N;i++)p[i]=p[i>>1]^(i&1);
function m(a,b,n=8){if(n===1)return a&b;const h=n>>1,L=(1<<h)-1,A=a&L,B=a>>h,C=b&L,D=b>>h,bd=m(B,D,h);return (m(A,C,h)^m(1<<(h-1),bd,h))|((m(A,D,h)^m(B,C,h)^bd)<<h)}
const T=Array.from({length:N},(_,w)=>Uint8Array.from({length:N},(_,a)=>{let z=0;for(let i=0;i<8;i++)z|=p[m(w,1<<i)&a]<<i;return z;}));

const rr=(x,r)=>((x>>r)|(x<<(8-r)))&255, R=x=>rr(x,7)^(x|rr(x,1));
const H=[];let f=Array.from({length:N},(_,i)=>i);
for(let h=0;h<56;h++){if(h>=16){const A=new Uint8Array(N);for(const x of f)A[x]++;H.push(A);}f=f.map(R);}
for(let i=10;i<40;i++)if(H[i].some((x,j)=>x!==H[i-10][j]))throw Error("histogram period");
const M=[Array.from({length:N},(_,i)=>i)];for(let i=1;i<40;i++)M.push(M.at(-1).map(R));
const result=[];
for(let i=0;i<10;i++){
 const A=H[i], supp=Array.from({length:N},(_,i)=>i).filter(j=>A[j]);
 const out=[];
 for(let d=0;d<40;d++){
  const W=Array.from({length:N},(_,b)=>{const a=new Int16Array(N);for(const x of supp)a[x]=p[M[d][x]&b]?-A[x]:A[x];for(let bit=1;bit<N;bit<<=1)for(let j=0;j<N;j+=2*bit)for(let l=j;l<j+bit;l++){const u=a[l],v=a[l+bit];a[l]=u+v;a[l+bit]=u-v;}return a;});
  let raw=[];
  for(let a=0;a<N;a++){
   if(T.slice(1).every(L=>W[L[1]][L[a]]!==0))raw.push(a);
  }
  out.push({raw});
 }
 result.push(out);
}

const E=[1];for(let i=1;i<255;i++)E.push(m(E[i-1],18));const ln=Array(256);
for(let i=0;i<255;i++)ln[T[E[i]][1]]=i;
const tags=[15,0,113,165,91,26,113,165,119,129,11,129,217,197,46,129,145,197,15,46,75,46,119,26,217,165,119,26,113,91,217,91,0,75,0,197,11,11,145,0];
const B=Array.from({length:40},(_,i)=>1n<<BigInt(i)), ix=new Map(B.map((x,i)=>[x,i]));
const Comp=Array(40).fill(0n), adj=Array.from({length:40},()=>[]);
let edges=0;
for(let i=0;i<40;i++)for(let j=i+1;j<40;j++){
 const Z=result[i%10][j-i].raw.map(a=>ln[a]);
 if(Z.includes(undefined))throw Error("marginal");
 const delta=(tags[j]-tags[i]+255)%255;
 if(Z.some(x=>Z.includes((x+delta)%255)))throw Error("gain pair");
 if(Z.length){adj[i].push(j);adj[j].push(i);edges++;}
 else {Comp[i]|=B[j];Comp[j]|=B[i];}
}
const pc=x=>{let k=0;while(x){x&=x-1n;k++;}return k;};
let alpha=0,nalpha=0;
function independent(A,k){
 if(!A){if(k>alpha){alpha=k;nalpha=1;}else if(k===alpha)nalpha++;return;}
 while(A&&k+pc(A)>=alpha){const b=A&(-A);A^=b;independent(A&Comp[ix.get(b)],k+1);}
}
independent((1n<<40n)-1n,0);
let visits=0;const color=new Int8Array(40).fill(-1), sat=new Uint32Array(40);
function colorable(k,used){
 visits++;if(k===40)return true;
 let u=-1,s=-1;
 for(let i=0;i<40;i++)if(color[i]<0){
  const v=40*pc(BigInt(sat[i]))+adj[i].length;if(v>s){s=v;u=i;}
 }
 for(let c=0;c<Math.min(used+1,13);c++)if(!(sat[u]&(1<<c))){
  color[u]=c;const add=[];for(const j of adj[u])if(color[j]<0&&!(sat[j]&(1<<c))){sat[j]|=1<<c;add.push(j);}
  if(colorable(k+1,Math.max(used,c+1)))return true;
  for(const j of add)sat[j]^=1<<c;color[u]=-1;
 }
 return false;
}
const chromaticLow=!colorable(0,0);
const long=[];for(let z=7,i=0;i<40;i++,z=R(z))long.push(z);
const A=long.map(z=>M.map(u=>u[z])), inv=new Uint8Array(256);
for(let a=1;a<256;a++)for(let b=1;b<256;b++)if(m(a,b)===1){inv[a]=b;break;}
let rank=0;
for(let j=0;j<40;j++){
 const u=A.findIndex((r,i)=>i>=rank&&r[j]);if(u<0)continue;
 [A[rank],A[u]]=[A[u],A[rank]];
 const p=inv[A[rank][j]];for(let l=j;l<40;l++)A[rank][l]=m(A[rank][l],p);
 for(let i=rank+1;i<40;i++)if(A[i][j]){const v=A[i][j];for(let l=j;l<40;l++)A[i][l]^=m(v,A[rank][l]);}
 rank++;
}
const orbitSumsOK=H[0].every((x,z)=>!x||M.reduce((a,f)=>a^f[z],0)===0);
const out={edges,alpha,nalpha,rank,visits,chromaticLow,orbitSumsOK,zeroTags:tags.filter(x=>!x).length,tags:new Set(tags).size};
if(edges!==584||alpha!==4||nalpha!==16||rank!==39||!orbitSumsOK||!chromaticLow||out.tags!==14||out.zeroTags!==4||H[0][0]!==2||long.some(x=>H[0][x]<5))throw Error(JSON.stringify(out));
console.log(out);

```
