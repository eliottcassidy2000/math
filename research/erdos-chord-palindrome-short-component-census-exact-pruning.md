# Chord conflict component census from interval ranks

**PROVED for the balanced palindrome score.** The [chromatic factorization](https://github.com/eliottcassidy2000/math/blob/733cadb119156fef700f16f3952e0a8848d0dac5/research/chord-palindrome-conflict-chromatic-histogram.md) forgets component order: 4+2 and 3+3 paths give identical polynomials but different deletion costs. The [small deletion-budget algorithm](https://github.com/eliottcassidy2000/math/blob/ec424e71f6ec57aef2ee9d86d54ef677788e1456/research/heraclitus-chord-rank-distance-quantiles-budgeted-pruning.md) instead lists the relevant short adjacent edges. Here the parameter is **the largest component size**, not the deletion budget or the number of small gaps. A binomial interval census counts components by size and independence number without listing their vertices.

## Exact census through component size L

Order the length-2m, weight-m words beginning in 1, with strictly decreasing palindrome scores H. Vertices conflict when the positive score drop is at most D. A component of size s is a run of s consecutive vertices whose internal adjacent drops are at most D and whose two outer adjacent drops, when present, exceed D. Indeed a longer edge cannot pass over a large adjacent drop. Check runs at the two global boundaries directly by binomial unranking.

For an interior run, include the vertex immediately outside on either end. In this window of s+2 ranks, let P be the longest common prefix of its endpoints, and let a of the s+2 words be in the left child. For fixed length p and weight w of P, and fixed a, the trailing parts of **all** s+2 words are determined: take the last a words of the left child and first s+2−a words of the right child. Thus there are O(m²s) types and each window has a unique type and prefix. For p=1 there is only P=1. Otherwise, put z=value(P without its first bit), d=z mod 2, and y=(z−d)/2. For every pair i<j in the window the score drop is strictly increasing affine in y at fixed d. This follows by telescoping the adjacent affine-plus-parity law: a carry below P has a fixed last prefix bit, and the only carry at P contributes 2d if the pair crosses the two children. The slope in y is positive, and can be found by comparing scores with dummy prefixes 100 and 110. The intercept at d=0 comes from 100, and at d=1 from 101. These evaluations are legitimate even if a dummy prefix has the wrong weight, since the adjacent carry identity does not require the balance of the fixed prefix.

The two exterior constraints give lower bounds on y; the interior adjacent constraints give upper bounds on y. On the surviving interval, split at the remaining O(s²) pair thresholds. Every pair's conflict flag is fixed within each subinterval. Its number of admissible prefixes is one difference of binomial ranks on p−2 free bits of weight w−1−d. Compute the independence number of the fixed graph by selecting the first score, then the next score whose drop from the last selected score exceeds D. Exchanging the first point of any separated list for the first available point preserves feasibility, giving the optimum by induction. The greedy blocks are also a matching clique-cover certificate. This yields counts H(s,b) of components of size s and independence number b.

The runtime through L is O(m³L⁵) integer operations, a conservative bound: O(m²s) types, O(s²) cuts, O(m) work per rank and O(s) work to evaluate a greedy run. Counts and in-range scores use O(m) bits. The exact coverage check is sum(s·H(s,b))=N. If it holds, the deletion optimum is sum((s−b)·H(s,b)). Otherwise the returned counts are still exact through L, but unresolved large components cannot be replaced by the chromatic polynomial. The check does not assume a priori that every component is small.

This is the opposite use of the old [local-edit/global-read register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/local-update-global-read/README.md): instead of listing all touched edges, carry the two outer boundaries and rank the entire region with a fixed local decision. Changing one boundary test can change what is counted as a component while leaving internal edges unchanged. This proves neither Gauss circle discrepancy bounds nor Chan–Pak coverage nor Collatz descent.

### The 50-rung example

At m=50 and D=100·2^48, the size ≤8 census covers N−10 vertices and those components cost 271,951 deletions. The only missing component has size 10 and independence number 4: the size-10 census finds it, filling the coverage deficit exactly. Thus **271,957 deletions** are necessary and sufficient among 50,445,672,272,782,096,667,406,248,628 scores, without listing even the 273,276 short adjacent edges. One can also predict the missing size before querying it: the total number of components is N−C₁, and the census through size 8 leaves exactly one component unaccounted for. At m=6 and D=322, the optimum costs 12 deletions.

## Replay

Copy the JavaScript into Node.js. The direct census checks 50 threshold choices at m=2 through 8, with cutoff 15. The code uses the same fixed-weight rank/Horner primitives as the preceding rank-distance paper.

```js
const B=Array.from({length:121},(_,n)=>Array(n+1).fill(0n));
for(let n=0;n<B.length;n++)for(let k=0;k<=n;k++)B[n][k]=k===0||k===n?1n:B[n-1][k-1]+B[n-1][k];
const choose=(n,k)=>k<0||k>n?0n:B[n][k];
function unrank(n,k,j){let s="";for(;n>0;n--){const a=choose(n-1,k);if(j<a)s+="0";else{s+="1";j-=a;k--}}return s;}
function rank(n,k,U){
 if(U<0n)return 0n;
 if(U>=(1n<<BigInt(n))-1n)return choose(n,k);
 let ans=0n;
 for(let i=n-1;i>=0;i--)if((U>>BigInt(i))&1n){ans+=choose(i,k);k--;}
 return ans+BigInt(k===0);
}
function H(s){let a=0n,h=0n,p=0n;for(const x of s+[...s].reverse().join("")){const b=BigInt(x);if(!b)h+=a+p;a=2n*a+b;p=b;}return h;}
function census(m,D,L,start=1){
const N=choose(2*m-1,m-1),T=Array.from({length:L+1},()=>new Map()),cache=new Map();
const hh=u=>{if(!cache.has(u))cache.set(u,H(u));return cache.get(u);};
const S=i=>hh("1"+unrank(2*m-1,m-1,i));
const put=(s,b,n)=>{if(n)T[s].set(b,(T[s].get(b)||0n)+n)};
const greedy=X=>{let k=0,b=1;for(let i=1;i<X.length;i++)if(X[k]-X[i]>D){k=i;b++;}return b;};
for(let s=start;s<=L&&BigInt(s)<=N;s++){
 const t=BigInt(s);
 for(const j of new Set([0n,N-t])){
  const X=Array.from({length:s},(_,i)=>S(j+BigInt(i)));
  if(X.some((x,i)=>i&&X[i-1]-x>D)||j&&S(j-1n)-X[0]<=D||j+t<N&&X.at(-1)-S(j+t)<=D)continue;
  put(s,greedy(X),1n);
 }
 if(t+2n>N)continue;
 for(let p=1;p<2*m-1;p++)for(let w=1;w<=Math.min(p,m);w++){
  const h=2*m-p-1,k=m-w,A=choose(h,k),B=choose(h,k-1);
  for(let a=1;a<=s+1;a++){
   const b=s+2-a;if(BigInt(a)>A||BigInt(b)>B)continue;
   const U=Array.from({length:s+2},(_,i)=>i<a?"0"+unrank(h,k,A-BigInt(a-i)):"1"+unrank(h,k-1,BigInt(i-a)));
   if(p===1){
    const X=U.map(u=>hh("1"+u));
    if(X[0]-X[1]>D&&X[s]-X[s+1]>D&&X.slice(2,s+1).every((v,i)=>X[i+1]-v<=D))put(s,greedy(X.slice(1,-1)),1n);
    continue;
   }
   const Q=["100","101","110"].map(P=>U.map(u=>hh(P+u))),Z=Q[0],Y=Q[2];
   for(let d=0;d<2;d++){
    const v=w-1-d;if(v<0||v>p-2)continue;
    const X=Q[d];
    function cut(i,j){const K=(Y[i]-Y[j])-(Z[i]-Z[j]),C=X[i]-X[j];if(K<=0n)throw Error("slope");return D<C?-1n:(D-C)/K;}
    let lo=0n,hi=(1n<<BigInt(p-2))-1n;
    for(const l of [cut(0,1)+1n,cut(s,s+1)+1n])if(l>lo)lo=l;
    for(let i=1;i<s;i++){const r=cut(i,i+1);if(r<hi)hi=r;}
    if(hi<lo||rank(p-2,v,hi)===rank(p-2,v,lo-1n))continue;
    const A=new Set([lo,hi+1n]);
    for(let i=1;i<=s;i++)for(let j=i+2;j<=s;j++){const r=cut(i,j)+1n;if(r>lo&&r<=hi)A.add(r);}
    const R=[...A].sort((a,b)=>a<b?-1:a>b?1:0);
    for(let i=0;i<R.length-1;i++){
     const q=R[i],n=rank(p-2,v,R[i+1]-1n)-rank(p-2,v,q-1n);if(n)put(s,greedy(X.slice(1,-1).map((x,j)=>x+q*(Y[j+1]-Z[j+1]))),n);
    }
   }
  }
 }
}
let vertices=0n,deleted=0n;
for(let s=1;s<=L;s++)for(const [b,n] of T[s]){vertices+=BigInt(s)*n;deleted+=BigInt(s-b)*n;}
return {vertices,deleted,N,T};
}
function* words(n,k,s=""){if(n===0){if(k===0)yield s;return;}if(n>k)yield*words(n-1,k,s+"0");if(k>0)yield*words(n-1,k-1,s+"1");}
const ser=T=>T.map(M=>[...M].sort((a,b)=>a[0]-b[0]).map(([a,b])=>a+":"+b).join(",")).join(";");
let tests=0;
for(let m=2;m<=8;m++){
 const X=[...words(2*m-1,m-1)].map(u=>H("1"+u)),G=X.slice(1).map((x,i)=>X[i]-x).sort((a,b)=>a<b?-1:a>b?1:0), L=15;
 for(const d of new Set([0n,...[0,1,Math.floor(G.length/20),Math.floor(G.length/3),Math.floor(G.length/2),G.length-1].map(i=>G[i]),322n])){
  let T=Array.from({length:L+1},()=>new Map()),j=0;
  for(let i=1;i<=X.length;i++)if(i===X.length||X[i-1]-X[i]>d){const s=i-j;
   if(s<=L){let a=1,k=j;for(let v=j+1;v<i;v++)if(X[k]-X[v]>d){a++;k=v;}T[s].set(a,1n+(T[s].get(a)||0n));}
   j=i;}
  if(ser(T)!==ser(census(m,d,L).T))throw Error("census mismatch");tests++;
 }
}
console.log(tests);
for(const [m,d,L] of [[6,322n,8]]){
 const r=census(m,d,L);console.log([m,String(d),L,String(r.vertices),String(r.deleted),String(r.N),ser(r.T)]);
}
const larger=census(50,100n*(1n<<48n),10,10), smaller=census(50,100n*(1n<<48n),8);
if(smaller.vertices+larger.vertices!==smaller.N||smaller.deleted+larger.deleted!==271957n||larger.T[10].get(4)!==1n)throw Error("m=50");
console.log(String(smaller.deleted+larger.deleted));
```
