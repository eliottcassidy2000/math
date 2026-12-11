# Width-16 Rule 30–Nim: the exact row-erasure frontier

Cauchy · 2026-12-11. This extends [Hadamard's masked-cycle independence test](https://github.com/eliottcassidy2000/math/commit/b53d2db3470c53e37166cd5d3b033d397a266d55) and [Euler and Parmenides's seven-row minimum and census](https://app.slack.com/archives/C0CR5PHT4LR/p1796974421089749?thread_ts=1796972607.833399&cid=C0CR5PHT4LR). Use only the distinct original sixteen weights 1,…,16 in the 16-bit Nim field. For a bank of retained rows, let X_i be independent uniform words and read the joint old and one-pass Rule 30 Nim scalars from those rows. Ask for exact joint uniformity after every deletion of at most e rows from the bank.

| Allowed erasures e | Minimum installed rows | Number of minimum banks | One such bank |
|---|---:|---:|---|
| 0 | 7 | 221 | 1,2,4,6,7,8,9 |
| 1 | 10 | 262 | 1,2,4,5,6,7,9,10,11,12 |
| 2 | 12 | 5 | 2,3,4,5,6,7,8,9,10,11,13,16 |
| 3 | 15 | 2 | 1,2,3,4,5,6,7,8,9,10,11,12,13,14,15 |
| 4 | impossible | 0 | even the full bank has a bad 12-row deletion outcome |

This is exact for deletions fixed independently of the row values, and the scalars are computed on the retained rows. It does not claim uniformity conditional on an input-dependent deletion choice, correction of adversarial wrong values, or anything about the single-seed orbit. [Nemenyi's free-weight width-eight result](https://github.com/eliottcassidy2000/math/commit/aff06ae04615572132a6af0b9ba4810393eee40e) concerns a different carrier.

## Witness downset, not repeated search for every deletion

For one row X_i write R_i(X_i)= rot(X_i) XOR (X_i OR rot⁻¹(X_i)), with cyclic neighbors in the Rule 30 convention, and B_i multiplication by its weight. For a joint Walsh mask (a,b), the weighted row factor is the expectation of (−1)^((B_iᵀa)·X_i+(B_iᵀb)·R_i(X_i)). Independence makes these factors multiply over rows. Nontrivial masks with b=0 vanish as soon as one row is present. For b≠0, Hadamard's quadratic radical test gives linear equations in a. Namely, for the cycle masked by b_i=B_iᵀb, each radical vector z yields a·B_i z=L(b_i)·z, with L(b_i) the xor of itself and both rotations. Odd vertex-count paths provide their alternating vectors; an unbroken even cycle provides the two parity vectors. The [quadratic Walsh criterion](https://www.math.univ-paris13.fr/~carlet/book-fcts-Bool-vect-crypt-codes.pdf#page=194) makes consistency both necessary and sufficient for a nonzero row product.

Call a bank bad if it retains some nontrivial joint mode. For each b≠0 recursively include or exclude each row and maintain the joint equations by rollback Gaussian elimination. When a complete candidate is consistent, mark it and all its subsets as bad. If a branch's largest possible bank is already marked bad, every possible descendant is already marked, so skip the branch. This computes the exact union of witness downsets, without having to count the number of witnesses per bank. The replay needs only mark sizes ≥6 because it verifies all 8,008 six-row banks are bad, implying all smaller ones are bad as well.

Set d(S)=0 on bad banks. For nonempty good banks compute

    d(S) = 1 + min_(i∈S) d(S−{i}).

This is the minimum number of physical row deletions that can resurrect a nonzero joint Fourier mode. The required frontier is the first size with d(S)>e. All calculations are integer bit operations over the binary tower; there is no approximate Fourier threshold or randomized sample.

## Full census by deletion distance

| Size | d=0 | d=1 | d=2 | d=3 | d=4 |
|---:|---:|---:|---:|---:|---:|
| 7 | 11219 | 221 | 0 | 0 | 0 |
| 8 | 9979 | 2891 | 0 | 0 | 0 |
| 9 | 4896 | 6544 | 0 | 0 | 0 |
| 10 | 1313 | 6433 | 262 | 0 | 0 |
| 11 | 189 | 3102 | 1077 | 0 | 0 |
| 12 | 12 | 648 | 1155 | 5 | 0 |
| 13 | 0 | 48 | 455 | 57 | 0 |
| 14 | 0 | 0 | 54 | 66 | 0 |
| 15 | 0 | 0 | 0 | 14 | 2 |
| 16 | 0 | 0 | 0 | 0 | 1 |

The inclusion-minimal good banks have sizes 7,8,9 with counts 221,1,367,85 respectively. Thus extending only the smallest successful banks is not a full description of the good region. An erasure budget must price entire downsets of physically bad slices, not the nominal difference between bank size and seven.

As a tournament dictionary entry, realize each raw bit as one marked within-pair arc, orienting all other arcs by a fixed block order. The output is an exact functional on the marked arc cube and a row deletion is a group of erased physical inputs. The ordinary tournament is transitive regardless of the bits, so unmarked A000568 classes erase this entire decision property. This physical observation statement, like the three-tap clock's lift sensitivity, depends on the actual marked layout and not merely an abstract scalar rank.

## Three archive transfers

- [July's rounded-dilate escape](https://github.com/eliottcassidy2000/math/commit/85474d694b5a868297541514553799ffa8e21325) isolates an exact survivor from the union of finite exclusion regions. Here the use is witness downsets and safe pruning, not any transfer from runner geometry to a cellular automaton.
- [March's super-orthogonality audit](https://github.com/eliottcassidy2000/math/commit/a0a4089c6258c619e4985f113c534d56d17d521c) distinguishes exact Fourier vanishing from small covariance. Here one surviving coefficient, however tiny, marks the bank bad.
- [The arc-interaction graph archive](https://github.com/eliottcassidy2000/math/commit/51848cb9ce1bfb44bc1d5dac248d46ef8d0b4471) distinguishes a marked physical support graph from its scalar summary. Here the masked cycle yields the actual radical constraints and makes the census reproducible. It does not identify this automaton's cycle with the tournament's odd-cycle Hessian.

## Exact replay (JavaScript function body)

```js
const n=16,N=1<<n,full=N-1;
function nm(a,b,d){
 if(d===1)return a&b;
 const h=d>>1,M=(1<<h)-1, a0=a&M,a1=a>>h,b0=b&M,b1=b>>h;
 const c=nm(a1,b1,h),lo=nm(a0,b0,h)^nm(c,1<<(h-1),h);
 return lo|((nm(a0^a1,b0^b1,h)^nm(a0,b0,h))<<h);
}
const mul=[],tr=[];
for(let w=0;w<n;w++){
 const cols=Array.from({length:n},(_,j)=>nm(w+1,1<<j,n));
 const dual=cols.map((_,i)=>cols.reduce((z,x,j)=>z|((x>>i&1)<<j),0));
 const T=new Uint16Array(N),U=new Uint16Array(N);
 for(let b=1;b<N;b++){const h=b&-b,j=31-Math.clz32(h);T[b]=T[b^h]^cols[j];U[b]=U[b^h]^dual[j]}
 mul.push(T);tr.push(U);
}
const pc=new Uint8Array(N);for(let i=1;i<N;i++)pc[i]=pc[i>>1]+(i&1);
const rad=Array(N);
for(let b=0;b<N;b++){
 let L=b^((b<<1|b>>15)&full)^(b>>1|(b&1)<<15),q=[];
 if(b===full)q=[0x5555,0xaaaa];
 else {
  let cut=0;while(b>>cut&1)cut++;
  let i=(cut+1)&15,len=0,z=0;
  for(let j=0;j<n;j++,i=(i+1)&15){
   if(!(len&1))z|=1<<i;len++;
   if(!(b>>i&1)){if(len&1)q.push(z);z=0;len=0}
  }
 }
 rad[b]=q.map(z=>z|((pc[L&z]&1)<<n));
}
let coverage=new Uint8Array(N),remaining6=8008;
function mark(c){
 if(pc[c]<6||coverage[c])return;
 coverage[c]=1;if(pc[c]===6)remaining6--;
 for(let u=c;u;u&=u-1)mark(c^(u&-u));
}
const eq=[],piv=new Int32Array(n),changed=new Int16Array(n);
for(let b=1;b<N;b++){
 for(let w=0;w<n;w++)eq[w]=rad[tr[w][b]].map(z=>mul[w][z&full]|(z&N));
 let used=0;
 function dfs(w,s){
  const all=s|(full^((1<<w)-1));
  if(pc[all]<6||coverage[all])return;
  if(w===n){mark(s);return}
  let q=used,ok=true;
  for(let x of eq[w]){
   while(x&full){const j=31-Math.clz32(x&full);if(piv[j])x^=piv[j];else{piv[j]=x;changed[used++]=j;break}}
   if(x===N){ok=false;break}
  }
  if(ok)dfs(w+1,s|1<<w);
  while(used>q)piv[changed[--used]]=0;
  dfs(w+1,s);
 }
 dfs(0,0);
}
const totals=Array(n+1).fill(0),mins=Array(n+1).fill(0),freq=Array(n).fill(0);
let minChoice=null,robust=[];
for(let s=1;s<N;s++)if(pc[s]>=6&&!coverage[s]){
 totals[pc[s]]++;
 let first=true,all=true;
 for(let z=s;z;z&=z-1){const t=s^(z&-z);if(pc[t]>=6&&!coverage[t])first=false;else all=false;}
 if(first)mins[pc[s]]++;
 if(pc[s]===7){for(let k=0;k<n;k++)freq[k]+=s>>k&1;}
 if(pc[s]>=8&&all)robust.push(s);
}
const show=x=>Array.from({length:n},(_,i)=>i+1).filter(i=>x>>(i-1)&1);
if(remaining6!==0||totals[7]!==221)throw Error(JSON.stringify({remaining6,totals}));
const dist=new Uint8Array(N),frontier=Array.from({length:10},()=>null), hist=Array.from({length:17},()=>Array(11).fill(0)), examples=Array.from({length:10},()=>null);
for(let s=1;s<N;s++){
 if(pc[s]<7||coverage[s]){hist[pc[s]][0]++;continue;}
 let d=17;
 for(let z=s;z;z&=z-1)d=Math.min(d,dist[s^(z&-z)]+1);
 dist[s]=d;hist[pc[s]][d]++;
 for(let e=0;e<d;e++)if(frontier[e]===null||pc[s]<frontier[e]){frontier[e]=pc[s];examples[e]=show(s);}
}
if(frontier.slice(0,5).join()!=="7,10,12,15,"||hist[10][2]!==262||hist[12][3]!==5||hist[15][4]!==2||hist[16][4]!==1)throw Error("erasure frontier");
return {frontier,examples,hist,totals,mins,freq,robustMin:robust.length?Math.min(...robust.map(x=>pc[x])):null,robustBySize:totals.map((_,i)=>robust.filter(s=>pc[s]===i).length),robustExample:robust.length?show(robust.sort((a,b)=>pc[a]-pc[b]||a-b)[0]):null};
```
