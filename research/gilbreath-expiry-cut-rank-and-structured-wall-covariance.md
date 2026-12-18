# Exact expiry rank at a wall cut, and a low-rank covariance across it

[Euler's susceptibility scan](https://github.com/eliottcassidy2000/math/blob/8298fed7ab0a9d5edc5f2bc049e2de91c6b63de5/research/gilbreath-hidden-markov-transition-susceptibility.md) computes a covariance times a vector. There is also an exact **separator dimension** for the full marked covariance. It depends on future-distinct deadlines, not the possibly enormous count of surviving marks. On the computed sixteen-million genuine prime *parity* tape, the exact unweighted cut rank peaks at **19** and becomes **one** as soon as the unique longest Pascal zero plateau is reached.

## The exact binary feasibility matrix has one dimension per deadline

Consider a fixed horizon N, after its compatible initial prefix. Set M_n=max_{j≤n} L_j for the left endpoints of the final windows, and let
```
 R(a) = min{j : L_j > a}, with R(a)=N+1 if absent.
```
At a cut n, a feasible prefix with last mark a has a≥M_n. Conversely any a in [M_n,n] is attainable if optional marks can be chosen freely: mark at every site through a, then use extremes through n. If the forced initial prefix ends after an earlier candidate, restrict to reachable a. Let d_n be the number of distinct truncated deadlines R(a) for these live a. Define the binary feasibility matrix with feasible prefixes as rows and arbitrary suffixes as columns, testing whether their join is safe.

For a suffix whose first mark is b (b=N+1 for no further mark), the old mark lasts long enough iff b≤R(a). If this holds, all acceptance after the mark b depends only on the suffix. Thus rows with the same deadline coincide and the rank is at most d_n. For the converse, order the distinct deadlines. For each finite deadline r choose the suffix whose first mark is at r and all later sites are marked; for the deadline N+1 choose an all-extreme suffix. The resulting square submatrix on one representative per deadline is unit triangular, since its entries are [r_column ≤ r_row]. Hence feasibility rank is **exactly d_n over every field**, and no smaller linear seam can preserve every future comparison.

## Covariance factorization and when it is sharp

In a supplied hidden-state mark law with k states, condition on overall safety. At cut n take C=(hidden state, truncated deadline) on surviving paths. Conditional on C, the prefix and suffix are independent even *after* conditioning on safety: the Markov weight factors at the hidden state, prefix safety is already decided, and the suffix safety condition sees only the deadline, not the original mark position. There are at most k d_n possible C.

For any families F of prefix observables and G of suffix observables, set U_c=E[F | C=c,safe], V_c=E[G | C=c,safe], and π_c=Pr(C=c | safe). Then the entire cross-covariance block is
```
 U (diag(π) − ππ^T) V^T,
 rank at most k d_n−1.
```
This includes the named transition indicators on opposite sides of the cut. One need not materialize their quadratic-size block. In the one-hidden-state model with all positive transition weights, the bound d_n−1 is sharp for some observables: use prefix deadline indicators and the suffix indicators of the test strings from the unit-triangular submatrix. Their uncentered joint table is a diagonal rescaling of that triangular matrix by positive prefix-class masses and suffix weights. Centering removes exactly the mass direction (a rank-one subtraction; the column sums over the exhaustive prefix classes vanish). Thus collapsing distinct deadline labels really can lose sensitivity. No claim is made that every choice of transition costs attains the bound.

## Pascal deadlines are successive record zero lengths

For the cap-three left wall on a parity tape beginning with a 1, L_j=1+the trailing zero-run length of its Pascal wall bits. Let b_n be the longest such run in the first n bits and B=b_N. Then M_n=1+b_n. Finite deadlines are the distinct first arrivals of zero-run lengths a=1,…,B; every a>B has the same deadline N+1. Consequently
```
d_n = max(0,min(n,B)−b_n) + [n>B].
```
In particular once b_n reaches B, d_n=1: every prefix surviving at that cut can accept **any** suffix of synthetic mark choices up to the specified horizon. In a model with no hidden state this also makes all cross-cut covariances zero from that point; with hidden states only their k-way seam remains.

On [Weil's sixteen-million true-parity census](https://github.com/eliottcassidy2000/math/blob/aad011ceee990030451baa555dc0e803e52f6fdd/research/weil-gilbreath-actual-parity-random-mark-series-unconditional.md), B=24, first reached at prefix length 1,451,863 (one-based). The direct parity replay below gives b_14=6 and d_25=19. Before n=14 the rank is at most n; from n=14 onward b_n≥6. Thus 19 is the proven maximum over this entire recorded horizon, with cross-covariance rank at most 19k−1, then k−1 after the record. Nothing here bounds the future global B, assumes actual heights are cap three, or gives a genuine prime-gap mark law.

```js
let s=6653;const rnd=n=>(s=(Math.imul(1664525,s)+1013904223)>>>0)%n;
function rank(A){let B=[],r=0;for(let v of A){while(v){let j=31-Math.clz32(v);if(B[j])v^=B[j];else{B[j]=v;r++;break;}}}return r;}
for(let N=2;N<=8;N++)for(let t=0;t<140;t++){
 const L=Array.from({length:N+1},(_,i)=>rnd(i+1));
 for(let cut=0;cut<=N;cut++){
  const R=a=>{for(let n=cut+1;n<=N;n++)if(L[n]>a)return n;return N+1;};
  let M=Math.max(...L.slice(0,cut+1)),U=Array.from({length:cut-M+1},(_,i)=>R(M+i)),C=[];
  for(let a of U){
   let v=0;for(let b=cut+1;b<=N+1;b++)if(b<=a)v|=1<<(b-cut-1);C.push(v);
  }
  if(rank(C)!==new Set(U).size)throw Error([N,cut,L]);
 }
}
const p=[];for(let x=3;p.length<=32;x+=2){let ok=true;for(let d=3;d*d<=x;d+=2)if(x%d===0){ok=false;break;}if(ok)p.push(x);}
const w=Array.from({length:32},(_,i)=>((p[i+1]-p[i])/2)&1);
for(let j=1;j<w.length;j*=2)for(let i=0;i<w.length;i++)if(i&j)w[i]^=w[i^j];
if(w.slice(0,14).join("")!=="10111111000000")throw Error("prime start");
let b=0,m=0,u=0;
for(let i=0;i<w.length;i++){b=w[i]?0:b+1;m=Math.max(m,b);const n=i+1,s=Math.max(0,Math.min(n,24)-m)+(n>24?1:0);u=Math.max(u,s);}
if(u!==19)throw Error("cut rank");

```
