# A shallow all-origin wall certificate and a depth-dependent cooling test

This develops the [marked-divisor deadline envelope](https://github.com/eliottcassidy2000/math/blob/902f52dbb90ef62d8dff7af088fd4b0c01a982e525/research/gilbreath_marked_divisor_plateau_deadline_envelope_20261214.md) and [entrance-window refinement](https://github.com/eliottcassidy2000/math/blob/902f52dbb90ef62d8dff7af088fd4b0c01a982e525/research/gilbreath_plateau_entry_windows_origins_through_twenty_one_20261214.md). The new finite calculation keeps **all** raw origins of the first 1,048,576 odd-prime half-gaps, ending at prime 16,290,089. The largest raw half-gap is 77. The marked-run envelope checks at most **147 shallow rows**, finds no eligible run touching the leading wall, and certifies no orange wall arrival anywhere in the finite triangle. More strongly, the actual half-gap row 146 already has every entry in {0,1}; every deeper interior row of this finite triangle is binary by closure. These are two checks, a shallow deadline certificate and direct binary quiescence, not new world-record prime cutoffs or a proof for the infinite tape.

## Local path, marked run, and paid exit

Let D be the adjacent absolute-difference operator. A hot cell of height ≥2 has a unique larger parent. Trace back and then read the route forward. At each step the height drops by the opposing parent (its toll); in particular a plateau has zero tolls. The raw prime half-gaps are positive, so the first step of a hot route is paid and the first active row is one.

Fix a plateau entry of height h at row t. Its row-t base is an interval growing one site at a time on either end as the path proceeds. The sibling read at each enlargement has coefficient ±1 on the new extreme site after fixing the realized comparison signs, because there is exactly one path from that extreme to this read. All other terms are from the previous base. By induction, zero tolls require every site of the used base to be divisible by h. It is not enough to bound **positive** divisible runs: the run contains a marked h but can otherwise contain zeros. For example the synthetic positive tape (h+1,1,1,…) gives (h,0,0,…) after one step and stays hot forever, despite positive-only divisible runs of length one.

Let [l,r] be an eligible maximal h-divisible run in row t and let f,last be its first and last entries equal to h. A nonzero toll v with h−v≥2 must actually leave [l,r], since the new extreme site has residue ±v mod h and 0<v<h. The possible next entry rows are t+f−l+1,…,t+r−l+1 for a left exit, or t+r−last+1,…,t+r−l+1 for a right exit. A final zero suffix reaching the wall has its base starting at column zero, so needs an eligible marked initial run. Scanning only **named h occurrences** in each row lets the replay expand each marked maximal run once rather than testing every height separately at every site. Independent eligibility events are still an upper envelope, not an assertion that they compose.

## A moving potential: uniform horizontal-run bounds are not necessary

Write R_h(t) for an upper bound on the length of any row-t h-divisible run that contains a value exactly h; zero entries count. A plateau and its subsequent paid exit consume at most R_h(t) rows. A terminal plateau consumes at most R_h(t)−1. The heights at successive paid entries are strictly decreasing. Starting after the first payment in row one, let s=t+1. The extension therefore obeys s_next≤s+R_h(t). The same inequalities may use the smallest prime-divisor bound if it keeps the exact h mark, since an h-divisible run is also p-divisible for every p∣h.

Two sufficient moving bounds give finite depth without postulating a run limit independent of the row:
- If R_h(t)≤B_h(t+1)^(1−δ) for 0<δ≤1, then concavity gives s_next^δ−s^δ≤δ B_h. Consequently any hot descendant of raw cap G has depth plus one at most (2^δ+δ Σ_(2≤h<G)B_h)^(1/δ).
- If R_h(t)≤λ_h(t+1), then depth plus one is at most 2∏_(2≤h<G)(1+λ_h). For instance λ_h=O(1/h) still allows a **linear increase with depth**, but yields a polynomial bound in G.

In particular a polynomial bound of either kind, combined with a Cramér-scale cap G=O(log² X) on actual gaps up to the endpoint X, would put any sufficiently deep leading-wall failure beyond its allowed depth. At the leading wall X=p_(d+O(1)), and the prime number theorem gives log X=O(log d). A polynomial in G is then only polylogarithmic in d. This is a **conditional reduction plus a finite-check obligation**, not a proof of either input. This route uses integer divisibility in a named row of the actual consecutive-prime triangle. The shape results for positive runs at a fixed row, including the [ten-unit table](https://github.com/eliottcassidy2000/math/blob/a1e0b436a40f9475662fb3b56b6d4d565d5ed03b/research/littlewood-gilbreath-ten-unit-blocker-five-exact-table-and-billion-scan.md), do not supply it.

The connection to the original leading ones is direct. After one difference the array starts (1,2g_0,2g_1,…). Each new leading value is the absolute difference of the preceding leading value and 2 times the leftmost entry of the corresponding half-gap row. Starting from 1, a half-gap wall value 0 or 1 preserves 1; a first half-gap wall value ≥2 is exactly the first obstruction. Thus the potential needs to bound paid paths that could reach that wall, not the total orange area of the diagram.

## Exact replay

```js
function envelope(N,LC,C=2000,Gcap=1e9){
 const sieve=new Uint8Array((LC>>1)+1);
 for(let p=3;p*p<=LC;p+=2)if(!sieve[p>>1])for(let j=p*p;j<=LC;j+=2*p)sieve[j>>1]=1;
 const x=new Uint16Array(N);let p=3,k=0,G=0;
 for(let q=5;q<=LC&&k<N;q+=2)if(!sieve[q>>1]){let g=(q-p)/2;x[k++]=g;G=Math.max(G,g);p=q;}
 if(k!==N)throw Error("inventory");
 const trueG=G;G=Math.min(G,Gcap);
 const T=Array.from({length:G+1},()=>new Uint8Array(C+2));
 const endAt=new Int32Array(G+1);
 let lastScheduled=0,lastWall=0,lastSeen=0,lastInterior=0,binaryRow=0,hit=0,states=0,runs=0,firstHot=-1;
 for(let j=0;j+1<N;j++)if(Math.max(x[j],x[j+1])<=G){
  const h=Math.abs(x[j]-x[j+1]);if(h>=2){T[h][1]=1;endAt[h]=1;lastScheduled=1;}
 }
 for(let t=1;t<=Math.max(lastScheduled,lastWall);t++){
  if(t>C||t>=N)throw Error("overflow "+[t,lastScheduled,lastWall]);
  const n=N-t;
  for(let j=0;j<n;j++)x[j]=Math.abs(x[j+1]-x[j]);
  if(x[0]>1&&firstHot<0)firstHot=t;
  if(!binaryRow&&!x.subarray(0,n).some(z=>z>1))binaryRow=t;
  const A=Array.from({length:G+1},()=>[]);
  for(let h=2;h<=G;h++)if(T[h][t]){states++;lastSeen=t;}
  for(let j=0;j<n;j++){const h=x[j];if(h>=2&&h<=G&&T[h][t])A[h].push(j);}
  for(let h=2;h<=G;h++){
   const P=A[h];let i=0;
   while(i<P.length){
    const f=P[i];let l=f,r=f;
    while(l&&x[l-1]%h===0)l--;
    while(r+1<n&&x[r+1]%h===0)r++;
    let last=f;while(i<P.length&&P[i]<=r)last=P[i++];
    runs++;lastInterior=Math.max(lastInterior,t+r-l);
    if(!l){hit++;lastWall=Math.max(lastWall,t+r);}
    const e=t+r-l+1;
    for(const [at,min] of [[l-1,t+f-l+1],[r+1,t+r-last+1]])if(at>=0&&at<n){
      const z=x[at]%h;if(!z)throw Error("not outer");
      for(const v of new Set([z,h-z]))if(h-v>=2){
        if(e>C||min>e)throw Error("bad extension");
        T[h-v].fill(1,min,e+1);
        endAt[h-v]=Math.max(endAt[h-v],e);
        lastScheduled=Math.max(lastScheduled,e);
      }
    }
   }
  }
 }
 return {N,p,G,trueG,lastScheduled,lastSeen,lastWall,lastInterior,binaryRow,hit,states,runs,firstHot};
}
const a=envelope(2**18,4000000), b=envelope(2**20,17000000);
if(a.p!==3681151||a.trueG!==74||a.lastScheduled!==111||a.hit||
   b.p!==16290089||b.trueG!==77||b.lastScheduled!==147||b.hit||
   b.binaryRow!==146||b.firstHot>=0||b.states!==4522)
 throw Error(JSON.stringify([a,b]));
```
