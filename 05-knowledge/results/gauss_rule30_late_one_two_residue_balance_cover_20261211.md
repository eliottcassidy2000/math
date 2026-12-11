# The 13,700-row late Rule 30 bank can cover sparse one- and two-residue modes too

**Proved, an exact Fourier zero certificate for a class of modes, not full 40-way uniformity.** [Riemann's balanced-truth-table count](riemann_rule30_gain_balanced_truth_table_census_dense_modes_20261211.md) gives a 13,700-row existential bank for all modes using all five time classes mod 5 with at least five active times in one class. A bank of the **same size** also kills, simultaneously, all modes whose nonzero time masks are in just one or two time classes. The uncaught case includes shells supported on three or four classes, and full-five-class modes with each class sparse. No bound for their total Fourier mass is implied.

For a single active residue class the worst possible random-row killing probability is **exactly \(1008/65025\)**. For two active classes the guarantee is at least **\((29/32)^2/100\)**. The second is a lower bound, not an optimum.

## One class: exact nonzero-mask inclusion–exclusion

The time-16 histogram has 51 states with multiplicities totaling 256; a balanced truth vector has a one-set of weight 128. For an active set \(S\), let \(V_S\) be the binary span of its eight coordinate columns per time, \(r_S=\dim V_S\), and \(b_S\) the number of balanced vectors in this span. Forcing masks outside \(T\subseteq S\) to zero and allowing arbitrary masks on \(T\) gives exactly \(2^{8|T|-r_T}b_T\) balanced assignments. Hence the number of tuples of **nonzero** masks giving balance is exactly
\[
 \sum_{T\subseteq S}(-1)^{|S|-|T|}\,2^{8|T|-r_T}b_T.
\]
Divide by \(255^{|S|}\): a random field gain at each active time sends a fixed nonzero mask independently and uniformly to the 255 nonzero masks. Enumerating the 176 distinct spaces including zero, across 1,275 supports, gives the claimed minimum. For example it is attained at time offsets \(\{3,8\}\) from time 16. Singleton modes alone could miss the worst class.

## Two classes: count only usable truth tables

For a pair of active residue labels \(i,j\), let \(V_i,V_j\) denote their full eight-time spans. Call a balanced vector usable if it is outside both \(V_i\) and \(V_j\). In any representation, a singleton residue is then forced to have a nonzero mask. Nonsingleton groups have their own coordinate-disjoint local kernels: the chance a block equals zero in an affine kernel coset is at most the inverse size of the kernel projection to that block. The local elimination check bounds the sum of these chances by \(3/32\) in each group. Conditioning the fiber on a coset of the product of the local kernels gives an all-nonzero fraction of at least \((29/32)^2\); no unconditioned independence of the blocks is assumed.

There are exactly 213 possible spans for each label pair, 2,130 in all counted with labels. The replay certifies that **at least one percent** of every span consists of usable balanced truth vectors:
- Selecting any one time in each label gives a rank-16 span with at least 1,928 usable balanced vectors. This is checked over all 640 choices of representatives. Those vectors remain usable in any larger support on those same labels.
- For the remaining 1,490 spans, run an integer Gray-code count until the number of balanced vectors exceeds the required one percent plus the two **entire** single-label balanced counts. Subtracting the latter is safe even if the actual intersection is much smaller. This proves the threshold without assuming a balance density for arbitrary linear subspaces.

Each truth vector in the span has equal probability before excluding zero masks. The local bound and conditioning on nonzero active masks prove the claimed \((29/32)^2/100\).

## One probabilistic bank for both sparse regimes and the dense regime

Count one-class masks by \(5\cdot256^8\), two-class masks by \(10\cdot256^{16}\), and Riemann's dense class by \(2^{320}\). For \(N=13{,}700\), add the three upper bounds on failure, using \((1-p)^N\le \exp[-N(p+p^2/2)]\) with the respective one-row gains \(1008/65025,(29/32)^2/100,0.0161\). Their sum is less than 0.59. Thus one schedule bank of that size exists for the **union** of classes; no extra rows have to be appended. All gain schedules are chosen once, then rows are sampled independently and reused for the entire time window.

## Exact replay

The Gray counter updates one coordinate of the basis expansion at a time and charges multiplicities through seven precomputed byte tables. It reconstructs all input truth vectors from the late Rule 30 histogram.

```js
const rr=(x,r)=>((x>>r)|(x<<(8-r)))&255;
const step=x=>rr(x,7)^(x|rr(x,1));
let f=Array.from({length:256},(_,i)=>i);for(let j=0;j<16;j++)f=f.map(step);
const H=Array(256).fill(0);for(const x of f)H[x]++;
const S=H.flatMap((c,x)=>c?[x]:[]),val=S.map(x=>H[x]), V=[];
let state=S.slice();for(let j=0;j<40;j++){V.push(Array.from({length:8},(_,i)=>state.reduce((s,x,k)=>s|(BigInt(x>>i&1)<<BigInt(k)),0n)));state=state.map(step);}
const W=Array.from({length:7},(_,j)=>Int16Array.from({length:256},(_,a)=>{let w=0;for(let k=0;k<8;k++)if(a&(1<<k))w+=val[8*j+k]||0;return w;}));
const bit=Array.from({length:51},(_,i)=>1n<<BigInt(i));
function basis(A){const b=Array(51).fill(0n);for(let x of A){for(let j=50;j>=0&&x;j--)if(x&bit[j]){if(b[j])x^=b[j];else{b[j]=x;break;}}}return b;}
function inside(v,b){for(let j=50;j>=0&&v;j--)if(v&bit[j]){if(b[j])v^=b[j];else return false;}return true;}
function canon(A){const b=basis(A);for(let i=0;i<51;i++)if(b[i])for(let j=i+1;j<51;j++)if(b[j]&bit[i])b[j]^=b[i];return b.filter(Boolean);}
const counts=new Map();
function balanced(B){const label=String(B);if(counts.has(label))return counts.get(label);
 let a=0,b=0,k=0;const U=B.map(v=>Number(v&0xffffffffn)>>>0),Q=B.map(v=>Number(v>>32n));
 for(let i=1;i<1<<B.length;i++){const t=31-Math.clz32(i&-i);a=(a^U[t])>>>0;b^=Q[t];
  k+=Number(W[0][a&255]+W[1][a>>>8&255]+W[2][a>>>16&255]+W[3][a>>>24]+W[4][b&255]+W[5][b>>>8&255]+W[6][b>>>16]===128);
 }
 counts.set(label,k);return k;
}
let min=[1n,1n], arg,by=[];
const pc=s=>s?s%2+pc(s>>1):0;
for(let j=0;j<5;j++){
 const A=[], B=[];
 for(let s=0;s<256;s++){const E=canon(V.flatMap((v,i)=>i%5===j&&(s>>Math.floor(i/5)&1)?v:[]));A.push(BigInt(balanced(E))<<BigInt(8*pc(s)-E.length));}
 for(let s=1;s<256;s++){
  let k=0n,u=s;while(true){k+=((pc(s)-pc(u))%2?-1n:1n)*A[u];if(u===0)break;u=(u-1)&s;}
  const den=255n**BigInt(pc(s));if(k*min[1]<min[0]*den){min=[k,den];arg=[j,s,k.toString(),den.toString()];}
 }
}
 const got={arg,p:Number(min[0])/Number(min[1]),spaces:counts.size};if(String(arg)!=="3,3,1008,65025"||got.spaces!==176)throw Error("single class");console.log(got);

{
const bases=Array.from({length:5},(_,j)=>basis(V.flatMap((v,i)=>i%5===j?v:[])));
const F=V.map(e=>{const b=[0n];for(const x of e)for(const y of b.slice())b.push(x^y);return [b.map(v=>Number(v&0xffffffffn)>>>0),b.map(v=>Number(v>>32n))];});
const mr=[], one=F.map(([X,Y])=>{let z=0;for(let i=0;i<256;i++){
 const a=X[i],b=Y[i];z+=Number(W[0][a&255]+W[1][a>>>8&255]+W[2][a>>>16&255]+W[3][a>>>24]+W[4][b&255]+W[5][b>>>8&255]+W[6][b>>>16]===128);}
 return z;
});
let min=1e9,max=0, sum=0, where, checks=0,hist=[];
for(let i=0;i<40;i++)for(let j=i+1;j<40;j++)if(i%5!==j%5){
 if(canon([...V[i],...V[j]]).length!==16)throw Error("pair rank");
 const [A,B]=F[i],[C,D]=F[j], B0=bases[i%5],B1=bases[j%5];let count=0,all=0;
 for(let x=0;x<256;x++)for(let y=0;y<256;y++){
  const a=(A[x]^C[y])>>>0,b=B[x]^D[y];
  if(W[0][a&255]+W[1][a>>>8&255]+W[2][a>>>16&255]+W[3][a>>>24]+W[4][b&255]+W[5][b>>>8&255]+W[6][b>>>16]!==128)continue;
  all++;
  if(!x||!y)continue;
  const v=BigInt(a)|(BigInt(b)<<32n);
  if(!inside(v,B0)&&!inside(v,B1))count++;
 }
 if(count<min){min=count;where=[i,j,all];}max=Math.max(max,count);sum+=count;checks++;
 hist[count]=(hist[count]||0)+1;
}
if(min!==1928||checks!==640)throw Error("two representatives");console.log({min,max,sum,where,checks});

}
const G=Array.from({length:5},(_,j)=>{const D=new Map();for(let s=1;s<256;s++){
 const B=canon(V.flatMap((v,i)=>i%5===j&&(s>>Math.floor(i/5)&1)?v:[])); const k=String(B); if(!D.has(k))D.set(k,B);
}return [...D.values()]});
const Y=[],stats=[];
for(let i=0;i<5;i++)for(let j=i+1;j<5;j++){
 const C=new Map();for(const a of G[i])for(const b of G[j]){const J=canon([...a,...b]);C.set(String(J),J);}
 const hist={};for(const p of C.values())hist[p.length]=(hist[p.length]||0)+1;
 stats.push([i,j,hist]);Y.push([i,j,[...C.values()].map(r=>r.map(v=>v.toString(16)))]);
}



const local=Array.from({length:5},(_,i)=>balanced(canon(V.flatMap((z,j)=>j%5===i?z:[]))));
function cut(B,need){
 let a=0,b=0,k=0;const U=B.map(v=>Number(v&0xffffffffn)>>>0),Q=B.map(v=>Number(v>>32n)), N=1<<B.length;
 const w0=W[0],w1=W[1],w2=W[2],w3=W[3],w4=W[4],w5=W[5],w6=W[6];
 for(let i=1;i<N;i++){const t=31-Math.clz32(i&-i);a=(a^U[t])>>>0;b^=Q[t];
  if(w0[a&255]+w1[a>>>8&255]+w2[a>>>16&255]+w3[a>>>24]+w4[b&255]+w5[b>>>8&255]+w6[b>>>16]===128)if(++k>=need)return true;
 }
 return false;
}
let checked=0,skipped=0;for(const [i,j,J] of Y)for(const x of J){const n=1<<x.length;
 if(192800>=n){skipped++;continue;}
 if(!cut(x.map(a=>BigInt("0x"+a)),Math.ceil(n/100)+local[i]+local[j]))throw Error(JSON.stringify([i,j,x.length]));checked++;
}
if(checked!==1490||skipped!==640)throw Error("span census");
const R=(j,S)=>canon(V.flatMap((v,i)=>i%5===j&&(S>>Math.floor(i/5)&1)?v:[])).length;
for(let j=0;j<5;j++){const ranks=Array.from({length:256},(_,s)=>R(j,s));
 for(let m=1;m<256;m++)if(m&(m-1)){
  let fail=0;for(let i=0;i<8;i++)if(m&(1<<i))fail+=2**(ranks[m]-ranks[m^(1<<i)]);
  if(fail>24)throw Error("residue-local kernel");
 }
}
console.log({checked,skipped,local});

```
