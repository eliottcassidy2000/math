# Which staggered overlap pools retain a marked Gilbreath digit?

For a folded nonnegative tape, the [Pascal overlap ledger](https://github.com/eliottcassidy2000/math/blob/83beb6dcc041ff2f088ce0fa5eee04684172bf65/research/gilbreath-staggered-overlap-minimal-interval-pooling.md) gives the apex as the binomial seed sum minus twice the binomial-weighted overlap sum. The [two-width test](https://github.com/eliottcassidy2000/math/blob/11d11d4faff67ab893faa240136588091eea6a35/research/ramanujan_gilbreath_two_width_overlaps_and_oriented_wall.md) chooses useful exact pools; the [marked staircase atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-staircase-address-survival.md) separates knowing the address from bounding the height. This note tests an *arbitrary given menu*, including holes in the coverage, mixed precisions, and additional divisibility facts. It does not supply the actual-prime bound required in the [deterministic analysis](https://arxiv.org/abs/2607.08712).

## A necessary and sufficient endpoint test

Let m_0,…,m_(n−1) be the overlaps on one row and let s_i=Σ_(h<i) m_h. A pool of [l,r) to p bits is s_r−s_l mod 2^p. Remove any row endpoint terms in the original loss formula before treating a report as an overlap sum. Fix a target Σ_i w_i m_i mod 2^K; write it as Σ_i d_i s_i, so
```
d = (−w_0, w_0−w_1, …, w_(n−2)−w_(n−1), w_(n−1)).
```
Use vertices 0,…,n and each pool's oriented edge l→r, truncated to p≤K. For j=1,…,K keep the edges with **p≥K−j+1**. In the resulting graph, every connected component C must satisfy
```
Σ_(i in C) d_i = 0 mod 2^j.
```
These conditions are necessary and sufficient on unrestricted overlap residues. For an apex mod 2^(K+1), take w_i from its Pascal coefficients on each row, then apply the test independently to the row menus. A known parity, such as the evenness of an interior overlap in an odd-wall/even-interior cone, is a free singleton report at p=1.

**Necessity and explicit failure witness.** If any component fails its sum test, add 2^(K−j) to the prefix registers on just that component. All crossing reports are at precision p≤K−j and therefore cannot notice; the target shifts nontrivially. Subtract the new s_0 from all registers if the first register is pinned. This does not affect anything because Σ d_i=0. The difference words can be lifted to nonnegative residues. The argument is about the report lattice; these particular lifts need not be attainable as folds.

**Sufficiency and decoder.** Build a spanning forest by adding edges from highest precision to lowest precision, skipping cycles. The sum of d on every final component is zero mod 2^K. Route d along the tree, with coefficient on each tree edge equal, up to orientation, to the sum on one side of its cut. For a tree edge at precision p, that side is a union of components made of edges of strictly greater precision: all those connections were already spanned before this edge was added. The test at j=K−p gives divisibility by 2^(K−p), with the p=K case requiring none. So multiplying that report by the routed coefficient makes its uncertainty a multiple of 2^K. This realizes the target using only a forest. It recovers the exact next digit if the report menu passes, not a prime height inequality.

The all-exact case is just component balance, and the one-bit wall read is its simplest odd component test. Higher digits are different: a component can pass at one level but fail at the next, even if equally precise pools at one end of the row outnumber the lower-precision pools. This is the same integral issue as gluing through a marked finite register: enough rank over a field does not repair a missing digit.

## Exact error and erasure budget

For each precision level j, let G_j be its retained endpoint graph. The minimum number of report entries on which two inputs can disagree while changing the target is
```
d* = min over j and C with sum_C d nonzero mod 2^j
          of the number of G_j edges crossing C.
```
Parallel reports count separately. The single-component shift from the necessity proof changes **exactly** the reports counted by this cut. Conversely, take any two inputs with different target and remove their disagreeing reports. The noiseless criterion fails in that remaining menu, so some component at some level has nonzero sum, and every original crossing edge at that level was among the deleted reports. This proves equality without assuming the input errors independently realize a physical fold. Thus e wrong reports and s erasures permit worst-case recovery exactly if 2e+s<d*. This extends the usual single-bit endpoint-cut test to a general Pascal target with heterogeneous precisions.

### How to compute the bad-cut minimum

At each precision use one [Gomory–Hu cut tree](https://pages.stern.nyu.edu/~rgomory/academic_papers/11_flows.pdf) with unit capacities (zero-weight links between disconnected components are allowed). It suffices to test its fundamental shores, a linear-size family once the tree is built. In fact, if an unbalanced shore C cuts k report edges, each tree edge crossing C has weight at most k, since its two endpoints are separated by that very graph cut. Delete all tree edges of weight at most k. Then C is a union of components of the remaining forest. If every deleted edge had a balanced fundamental shore, every such component would balance as well, by subtracting the balances of branches outside it from the full zero sum. This contradicts C being unbalanced. Therefore some tree shore witnesses an unbalanced cut of size at most k. A fundamental tree shore realizes its weight as an actual cut capacity, so the minimum is exact. This gives a polynomial-time certification and an explicit ambiguity witness for the report menu; it does not assert a polynomial-time decoder for arbitrary corrupt reports.

## A guarded consecutive-prime fixture

At depth three the top overlap weights are (1,2,1). Keep the total of all three top overlaps mod 4 and only the central singleton mod 2. Keep every later overlap individually mod 4 and all top seeds mod 8. The weighted top sum cannot be recovered mod 4: the central weight differs by one from the whole-interval weight, and that missing extra read is a genuine obstruction even on fold tapes.

Take the two consecutive-prime segments
```
2927, 2939, 2953, 2957
3049, 3061, 3067, 3079
```
and prepend a **synthetic** odd guard 1 to each tape of three actual gaps. The seeds are (1,12,14,4) and (1,12,6,12), equal mod 8. Their overlap rows are
```
(1,12,4)   (2,2)   (8)
(1,6,6)    (6,6)   (0)
```
and independently agree on every proposed report. The two apices are 1 and 5 and therefore differ mod 8. Refining that single top middle report to mod 4 separates them. The guard is not the actual anchored prime-2 wall; neither tape claims an actual counterexample.

## Independent exact replay

The endpoint test was compared with all compatible prefix-register changes for 2,000 deterministic small menus (length 2–4, precision 1–3). The following also checks the two prime segments for consecutiveness by trial division.
```js
let rng=17;function rnd(n){rng=(Math.imul(rng,1664525)+1013904223)>>>0;return (rng>>>10)%n;}
function predicts(n,K,reads,w){const d=Array(n+1).fill(0);for(let i=0;i<n;i++){d[i]-=w[i];d[i+1]+=w[i];}for(let j=1;j<=K;j++){const a=Array.from({length:n+1},(_,i)=>i);function f(x){while(x!==a[x])x=a[x];return x;}for(const [l,r,p] of reads)if(p>=K-j+1)a[f(l)]=f(r);const b=Array(n+1).fill(0);d.forEach((z,i)=>b[f(i)]+=z);if(b.some(z=>z%(1<<j)))return false;}return true;}
for(let k=0;k<2000;k++){const n=2+rnd(3),K=1+rnd(3),q=1<<K;const reads=[];for(let l=0;l<n;l++)for(let r=l+1;r<=n;r++){const p=rnd(K+1);if(p)reads.push([l,r,p]);}const w=Array.from({length:n},()=>rnd(q));let zero=true;for(let i=0;i<q**n;i++){let a=[0],u=i;for(let j=0;j<n;j++){a.push(u%q);u=Math.floor(u/q);}if(reads.every(([l,r,p])=>(a[r]-a[l])%(1<<p)===0)&&w.reduce((z,v,j)=>z+v*(a[j+1]-a[j]),0)%q){zero=false;break;}}
if(zero!==predicts(n,K,reads,w))throw Error(JSON.stringify({reads,w,K}));}
console.log("2000 verified");
const isPrime=n=>{for(let j=2;j*j<=n;j++)if(n%j===0)return false;return n>1;};
const pairs=[[2927,2939,2953,2957],[3049,3061,3067,3079]];
const seen=pairs.map(w=>{
 const q=[];for(let i=w[0];i<=w.at(-1);i++)if(isPrime(i))q.push(i);
 if(q.join()!==w.join())throw Error("not consecutive");
 const a0=[1,...w.slice(1).map((v,i)=>v-w[i])];let a=a0,m=[];
 while(a.length>1){m.push(a.slice(1).map((v,i)=>Math.min(v,a[i])));a=a.slice(1).map((v,i)=>Math.abs(v-a[i]));}
 return {apex:a[0],sig:[...a0.map(v=>v%8),m[0].reduce((s,v)=>s+v,0)%4,m[0][1]%2,...m.slice(1).flat().map(v=>v%4)].join()};
});
if(seen[0].sig!==seen[1].sig||seen[0].apex!==1||seen[1].apex!==5)throw Error("bad fixture");
```
