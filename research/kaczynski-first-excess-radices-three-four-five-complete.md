# First-excess location: all lane counts in radices 3, 4, 5

This completes the missing small radices in the theorem of 60ad3b0bd8c6349425c94723cd2b7ef8e79d8190 and its extensions c69c94b185352d603eb4c4eeefd8ba4beb157ba5 and a7bcce32a10a8647a90e7cdf503e7d9cacb2ec5e. Euler's closed binary formula (3b9f1d558ade85dec5e18fdc13547d74503de0fe) is the remaining b=2 case. Thus all radices 2 through 20 are now covered for ALL lane counts, with the special binary maximum and, at the first-excess fold for b>=3, the alternating/one-defect maximum.

## A two-step synchronizer for primary edges

Set m=2b−1, b>=3. On the five-state carry range [-2,2], as before, allow extended labels d∈[-1,2b]; the recurrence c'=(k+c−d)/b stays in range (its quotient is strictly between −3 and 3). For primary k∈{b−1,b}, the difference of two possible successor numerators at a given step is at most 5. Consequently the diameter of the set of possible outputs is at most one for b>=3. After two consecutive primary steps the numerator diameter is at most 2<b, so the output is *unique* if any primary path exists. This is a two-step synchronizer even in the small radices where one-step uniqueness fails.

Extend every word and its carries antiperiodically as before: k_(i+r)=m−k_i, d_(i+r)=m−d_i, c_(i+r)=−c_i. If every three consecutive positions admits a primary path in the five-state range, define a_i to be the common output after the two-position block i,i+1. Such outputs exist because they are prefixes of triples. Any primary triple starting i must take a_i as its middle carry and then reach a_(i+1). Thus the sequence c_(i+2)=a_i gives a consistent primary path at every index. Under reflected extension a_(i+r)=−a_i, so it closes with the actual anti-return. This would make the target central. Therefore each noncentral target has a concrete *forbidden triple*, which has no primary path. For r>=3 its sites are distinct and the signed seam can be rotated away from its interior via the same weight-preserving affine bijection as in the earlier proof.

For L positions use B=b^L and convolution f_L(s)=sum over k sum k_i b^i=s of product binom(m,k_i). As before the local matrix P_E(c,e)=f_L(E+B e-c) preserves actual endpoints; under extended labels its intermediate carries stay in range. An aggregate E is forbidden iff no E+B e-c equals a sum of L primary digits. For triples it suffices to cover the overrange [−(1+b+b²), 2b(1+b+b²)], since all labels lie in [-1,2b].

For b=4 and b=5 the exact convex bank certifies every forbidden triple (130 and 276 respectively), with weight denominator W=64b² and entrywise gain factor 1+1/W. For b=3 the triple bank leaves exactly eight sums −12,−4,15,23,42,50,69,77. Append one further position (for r>=4), allowing its digit to be any integer from −1 to 6: the 22 distinct extended sums all pass the four-position bank. As before the convex inequality preserves the entire exterior exactly, so a nonzero noncentral fiber cannot maximize. The handful of shorter lane counts is tested directly below.

## Exact replay for local banks

```js
function run(b,L,input=null){
 let m=2*b-1,bin=[1n];
 for(let i=1;i<=m;i++)bin.push(bin[i-1]*BigInt(m-i+1)/BigInt(i));
 let f=[1n],B=1,prim=[0];
 for(let i=0;i<L;i++){
  let g=Array(f.length+m*B).fill(0n);
  for(let j=0;j<f.length;j++)for(let k=0;k<=m;k++)g[j+k*B]+=f[j]*bin[k];
  f=g;prim=prim.flatMap(x=>[x+(b-1)*B,x+b*B]);B*=b;
 }
 const P=D=>Array.from({length:25},(_,i)=>f[D+B*(Math.floor(i/5)-2)-(i%5-2)]||0n),cs=new Set;
 for(let s of prim)for(let c=-2;c<=2;c++)for(let e=-2;e<=2;e++)cs.add(s-B*e+c);
 const v=[...cs].sort((a,b)=>a-b).map(d=>[d,P(d)]),W=BigInt(64*b*b),fail=[];
 const Dset=input??Array.from({length:(2*b+1)*(B-1)/(b-1)+1},(_,i)=>i-(B-1)/(b-1)).filter(D=>!cs.has(D));
 for(let D of Dset){
  let A=P(D),best=null;
  for(let i=0;i<v.length&&!best;i++)for(let j=i;j<v.length&&!best;j++){
   let lo=0n,hi=W;
   for(let k=0;k<25;k++){
    let p=v[i][1][k]-v[j][1][k],q=A[k]*(W+1n)-W*v[j][1][k];
    if(p>0n){if(q>0n){let l=(q+p-1n)/p;if(l>lo)lo=l}}
    else if(p<0n){if(q>0n){lo=W+1n;break}let h=(-q)/(-p);if(h<hi)hi=h}
    else if(q>0n){lo=W+1n;break}
   }
   if(lo<=hi)best=[v[i][0],v[j][0],lo];
  }
  if(!best)fail.push(D);
  else{let [x,y,w]=best,p=P(x),q=P(y);
   if(A.some((z,k)=>w*p[k]+(W-w)*q[k]<(W+1n)*z))throw Error("replay");
  }
 }
 return {b,L,count:Dset.length,fail};
}
const a=run(3,3),c=run(4,3),d=run(5,3);
if(String(a.fail)!=="-12,-4,15,23,42,50,69,77"||c.fail.length||d.fail.length)throw Error("triple");
const tail=[...new Set(a.fail.flatMap(D=>Array.from({length:8},(_,i)=>D+27*(i-1))))];
const e=run(3,4,tail);
if(e.count!==22||e.fail.length)throw Error("quadruple");
```
Each search was executed and each output was independently verified entrywise as exact integers.

## The central ternary case: one-switch cone

The earlier all-r central polymer theorem already handles b>=4; b=3 needs a separate sharper argument. The relative carry states {-1,0,1} suffice for central words. The central type k=2 gives the matrix D and the reflected alternative is R D R where R exchanges endpoints:
  D=[[1,10,0],[0,10,1],[0,5,5]],
  A=D R=[[0,10,1],[1,10,0],[5,5,0]].
Move all R's to the gaps between factors inside the reflected trace. The fiber is now the ordinary trace of a product of A (alternating adjacency) and D (same-sign defect). Its number of A factors is odd, so #D ≡ r−1 mod 2. Conversely each such word represents the two globally complementary central words.

There is a rank-one identity
  A−D = u v^T, u=(-1,1,5)^T, v=(1,0,-1)^T.
For any exterior product X, replacing a defect D by A increases trace by v^T X u. For every exterior of length >=5 this is strictly positive: use the invariant cone of vectors x with x_1>0 and
  97 x_1 <= 100 x_0 <= 103 x_1,
  82 x_1 <= 100 x_2 <= 94 x_1.
Both A,D preserve this cone. This is checked by linear inequalities at its four generating corner rays; all 32 words of length five applied to u lie in the cone (exact replay). Every vector in the cone has x_0>x_2. Hence for r>=6 one may change any two defects to alternating factors, one at a time algebraically while retaining the entire exterior, and strictly increase the trace. The intermediate word may have wrong parity, but the final word has the original admissible parity. Repeat to zero defects at odd r or one at even r. All corresponding central words give equal trace by cyclic rotation.

```js
const A=[[0n,10n,1n],[1n,10n,0n],[5n,5n,0n]],D=[[1n,10n,0n],[0n,10n,1n],[0n,5n,5n]];
const app=(M,x)=>M.map(row=>row.reduce((s,a,j)=>s+a*x[j],0n));
const ok=x=>x[1]>0n&&97n*x[1]<=100n*x[0]&&100n*x[0]<=103n*x[1]&&82n*x[1]<=100n*x[2]&&100n*x[2]<=94n*x[1];
let vs=[[-1n,1n,5n]];
for(let n=0;n<5;n++)vs=vs.flatMap(x=>[app(A,x),app(D,x)]);
if(!vs.every(ok))throw Error("entry cone");
for(let x of [[97n,100n,82n],[97n,100n,94n],[103n,100n,82n],[103n,100n,94n]])if(!ok(app(A,x))||!ok(app(D,x)))throw Error("invariant");
```

For b=3, exact residue enumeration through r=5 completes both the small central and noncentral cases; b=4,5 need only r=2. The direct maximum counts are 4,2,8,2 for b=3 at r=2,3,4,5, and 4 for b=4,5 at r=2. To verify exact maximizer *locations*, generate central words with minimum same-sign adjacency count, including the reflected boundary, and compare the residue set with the exact convolution maxima:
```js
for(let b=3;b<=5;b++){
 let m=2*b-1,bin=[1n];for(let i=1;i<=m;i++)bin.push(bin[i-1]*BigInt(m-i+1)/BigInt(i));
 for(let r=2;r<=(b===3?5:2);r++){
  let mod=b**r+1,F=Array(mod).fill(0n);F[0]=1n;let w=1;
  for(let i=0;i<r;i++){let G=Array(mod).fill(0n);for(let k=0;k<=m;k++)for(let z=0;z<mod;z++)G[(z+k*w)%mod]+=F[z]*bin[k];F=G;w*=b}
  let best=F.reduce((a,c)=>a>c?a:c),win=F.map((x,i)=>x===best?i:-1).filter(x=>x>=0),exp=new Set;
  for(let mask=0;mask<2**r;mask++){let d=Array.from({length:r},(_,i)=>mask>>i&1),def=d.slice(1).filter((x,i)=>x===d[i]).length+Number(d[r-1]!==d[0]);if(def!==(r%2?0:1))continue;let t=d.reduce((s,x,i)=>s+(b-1+x)*b**i,0)%mod;exp.add(t)}
  if(String(win)!==String([...exp].sort((a,c)=>a-c)))throw Error("small "+b+" "+r);
 }
}
```

All statement scopes concern alternating repunit weighted fiber maxima, not general pi digit frequency. The mechanistic connection to the binary missing-residue convolution is that the reflected seam preserves a unique output after a bounded number of primary edges; the ternary cone then measures the sign of a single rank-one trace difference, not its absolute norm. Other archive links: named comparison-algebra mixed trace (rank-one hidden direction), Fibonacci/Zeckendorf guarded states (two-step synchronization), and Collatz handoff exterior invariance (retain the input/output frame while changing an internal block). This is a concrete three-to-five transition: the five carry states do not require five primary steps, and the ternary central chart's three states have a four-corner invariant cone.
