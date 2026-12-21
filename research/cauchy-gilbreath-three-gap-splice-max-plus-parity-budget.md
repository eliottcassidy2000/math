# A max-plus height screen for three adjacent Gilbreath splice gaps

[Heraclitus's two-gap parity budget](./heraclitus-gilbreath-two-gap-splice-parity-sufficient-budget.md) does not iterate by simply counting the parity of each new edge driver. With binary reference driver word (0,1,1) and three entering heights (3,3,3), the three apparent parity allowances are 2,3,3 (each height satisfies allowance plus one). The actual diagonals are
```
X = 3,3,2,1
Y = 3,0,3,1,0
Z = 3,0,0,3,2,2
```
so the third apex is 2, not binary. The reference word is valid (it comes from the binary raw row (1,1,0)). Reheating on the second edge is genuine here.

## Exact upper-transport rule

For each live suffix entry keep its exact parity p in {0,1} and an upper bound U. If U has that parity, its independent lift box is {p,p+2,...,U}. Under an absolute difference of a right cell (p,U) and its left driver (q,V), the new parity is p XOR q and the largest possible magnitude in the independent local box is
```
max(U-q,V-p).
```
Each candidate bound is attained at a pair of box endpoints. Applied row by row this is a sound upper bound even for correlated actual heights, not an assertion that all local maximizing lifts can occur together. It folds the whole suffix simultaneously rather than repeating the two-gap strip assumption. At the left boundary after the reset, use the known exact binary reference driver, i.e. q=V. At each suffix apex stop that edge only after it has driven the next edge's last update.

For a common initial cap C, write each evolving upper bound as max(C+A,B). Use a separate A track for each parity of C, initialized by rounding C down to the initial cell parity: A=-p for an even C, and A=p-1 for an odd C. All initial B terms are minus infinity. The update above is max-plus, so the two A tracks and the common B track propagate separately. A B term can be injected only by a binary reference driver, hence B never exceeds one. Thus each terminal A directly gives its largest permissible C (test C+A<=1 and round back to its parity). This removes any need to replay once for each proposed incoming cap. For arbitrary independent starting caps, the same transport gives linear constraints on each initial cap by retaining a labeled A track per source.

## Whole three-gap families on the 131 wheel

Use Heraclitus's same 64 high-ratio ranks. Follow the earliest completion through rank i-1; permit any compatible three appended gaps through rank i+2. All three are bounded by T=(L[i+2]-E[i-1])/2, irrespective of the two interior choices. Up to reset 120 use C=max(T,63), because actual absolute differences never increase the maximum. The indexed ending tape gives the parities of the three entries at reset, since parity propagates by XOR for the first 120 rows as well. The preceding earliest reference is binary at row 120; its leading odd column through the reset is checked literally.

All **64 full three-gap families** pass; the selected ranks range from 179,960 to 235,521. The minimum common-cap margin in the new screen is **9,115** at rank **180,717**, with T=80,585 and largest acceptable rounded C=89,700. Its actual supplied cap yields terminal upper bounds (0,1,0). This certifies these first three appended wall entries, not the rest of an arbitrary continuation or a new minimum wheel cutoff.

## Reproduction

```js
const N=1<<20,M=16290089,f=new Uint16Array(M+1),p=[],c=[];
for(let q=3;q*q<=M;q+=2)if(!f[q])for(let x=q*q;x<=M;x+=2*q)if(!f[x])f[x]=q;
for(let x=3;x<=M;x+=2){if(!f[x])p.push(x);if(!f[x]||f[x]>131)c.push(x);}
if(p[N]!==M)throw Error("prime tape");
const E=new Int32Array(N+1),L=new Int32Array(N+1);
for(let k=1,j=0;k<=N;k++){do{j++}while((c[j]^p[k])&2);E[k]=j;}
L[N]=c.length-1;
for(let k=N-1,j=L[N];k>=0;k--){do{j--}while((c[j]^p[k])&2);L[k]=j;}
const score=i=>(c[L[i]]-c[E[i-1]])/(2*i),all=[];
for(let a=0;a<N-2;a+=6000){
 const z=[];
 for(let i=Math.max(1,a);i<Math.min(N-2,a+6000);i++)if(score(i)>.30)z.push(i);
 z.sort((i,j)=>score(j)-score(i)||i-j);
 all.push(...z.slice(0,8).filter(i=>i>100));
}
all.sort((i,j)=>score(j)-score(i)||i-j);
const A=all.slice(0,64),n=Math.max(...A)-1,R=120;
let J=Int32Array.from({length:n},(_,j)=>(c[E[j+1]]-c[E[j]])/2),cap=0,wall=1;
for(const x of J)cap=Math.max(cap,x);
for(let r=0;r<R;r++){
 wall=Math.abs(wall-2*J[0]);if(wall!==1)throw Error("head");
 for(let k=0;k<n-r-1;k++)J[k]=Math.abs(J[k]-J[k+1]);
}
if(cap!==63||J.slice(0,n-R).some(x=>x>1))throw Error("reset");
function run(i,C){
 const k=i-1,n=2**Math.ceil(Math.log2(k)),z=new Uint8Array(n);
 for(let j=0;j<k;j++)z[j]=((c[E[k-j]]-c[E[k-j-1]])>>1)&1;
 for(let h=1;h<n;h*=2)for(let j=0;j<n;j+=2*h)
  for(let u=0;u<h;u++)z[j+h+u]^=z[j+u];
 const s=Int32Array.from({length:3},(_,j)=>((p[i+j]-p[i+j-1])>>1)&1);
 for(let r=0;r<R;r++){s[2]^=s[1];s[1]^=s[0];s[0]^=z[r];}
 const Ae=s.map(q=>-q),Ao=s.map(q=>q-1),B=[-Infinity,-Infinity,-Infinity],ends=[],T=[Infinity,Infinity];
 for(let r=R;r<k+3;r++)for(let j=2;j>=0;j--){
  if(r===k+j){
   ends[j]=Math.max(C+(C&1?Ao[j]:Ae[j]),B[j]);
   T[0]=Math.min(T[0],1-Ae[j]);T[1]=Math.min(T[1],1-Ao[j]);
   if(B[j]>1)throw Error("binary input constant");
   continue;
  }
  if(r>k+j)continue;
  const v=j?s[j-1]:z[r],q=s[j];
  Ae[j]=Math.max(Ae[j]-v,j?Ae[j-1]-q:-Infinity);
  Ao[j]=Math.max(Ao[j]-v,j?Ao[j-1]-q:-Infinity);
  B[j]=Math.max(B[j]-v,j?B[j-1]-q:v-q);
  s[j]=q^v;
 }
 const max=Math.max(T[0]-(T[0]&1),T[1]-((T[1]-1)&1));
 if(Math.max(...ends)>1)throw Error("splice "+i);
 return max-C;
}
let min=Infinity,arg=-1;
for(const i of A){
 const C=Math.max(cap,(c[L[i+2]]-c[E[i-1]])/2),x=run(i,C);
 if(x<min){min=x;arg=i;}
}
if(A.length!==64||Math.min(...A)!==179960||Math.max(...A)!==235521||min!==9115||arg!==180717)throw Error("census");
```

Archive lenses: [binary exposed rays](./heraclitus-gilbreath-binary-reference-exposed-ray-clock.md) supply the one-edge clock; [structured shared-middle bounds](./erdos-gilbreath-shared-middle-cap70-fourteen-bit-certificate.md) warn against replacing a common driver by independent magnitudes without declaring the relaxation; [shifted reserve ladders](./cauchy-gilbreath-shifted-short-tape-reserve-ladder.md) separate entering height from the credits it can still use. The max-plus transport retains exactly which edge pays which adjacent cost, but does not turn the indexed wheel candidates into consecutive primes.
