# Rare-one Rule 30 inverse registers: exact stationary exponents, and the Gilbreath Pascal contrast

2026-12-22. Continue the [physical quotient and sharp fair mixing](https://github.com/eliottcassidy2000/math/blob/2f87e1b3a8603017c35a3a1b108fb6bae8b818cf/research/euclid-rule30-physical-quotient-sharp-output-feedback-mixing.md), now with iid raw input 1 of probability p, 0<p<1. The regime p→0 is not the physical single-impulse center-column sequence.

## Exact graph reduction

Use the physical depth-k state space S_k and maps T_0,T_1 from that note. All S_k states are reached from zero using 2k feedback-selected raw bits, so a two-letter BFS gives the entire physical state space without enumerating 4^k histories. Each stationary probability is positive. The raw-zero functional graph has c cycles. Define the single-pulse graph on those cycles: one raw 1 at any cycle phase followed by raw zeros until the next cycle.

**Theorem (any finite irreducible two-letter deterministic chain).** Suppose the single-pulse graph has a unique sink strongly connected component, and choose any cycle L in that component. In the original state graph assign weight 1 only to a raw-one edge whose source is NOT a raw-zero cycle vertex; all other edges have weight 0. Let d(x) be the shortest weighted path from any state of L to x. Then, as p→0,

    π_p(x) = Θ(p^(d(x) + 1[x is not on a raw-zero cycle])).

In particular this yields the exact power for the zero-register state (which is a raw-zero fixed point). Every cycle in the sink component has d=0; the definition is independent of the representative cycle.

Proof: By the Markov chain tree theorem, the valuation of the unnormalized root weight is the least number of 1 edges in an in-arborescence to that root: each term is p^a(1-p)^b, with positive coefficient, so no cancellation. Every zero cycle other than a root's own must pay for one outgoing rare edge. Rooting at L needs precisely c−1 of those: choose a single-pulse path from each other cycle toward L, using a decreasing distance in the cycle graph; ordinary zero trajectories from transients complete the tree. If the root is a cycle vertex x, the baseline is c−1; otherwise the baseline is c. The path from L to x in any tree pays at least d(x) further rare-one edges with transient sources. Conversely contract each zero cycle to one node for the weighted shortest path, removing loops. Expand a simple shortest path to x, using its required one exit per visited cycle and zero steps within those cycles. If x is a cycle phase, append zero steps to that phase. Attach every other cycle by an isolated pulse then ordinary zeros along a decreasing single-pulse graph distance to some on-path cycle (all cycles can reach L). If such an attachment reaches an already selected route earlier, stop there. Remaining transient states follow T_0 until a selected path or cycle is reached. This makes an in-arborescence with exactly the baseline plus d(x) one edges. The denominator valuation is c−1. Thus the formula is exact. This includes multicycle sink SCCs; the numerics below have a singleton sink.

## Physical Rule 30 exact computation

Every row below is an exact graph computation, not a fit to floating stationary probabilities. The canonical cycle reached by a single pulse from zero is the unique sink of the single-pulse graph at each tested k (all cycles reach it, its own pulses return to it). At depth 8 some noncanonical pulses reach a different cycle, so the stronger assertion that EVERY pulse immediately enters the sink is false.

| k | physical states | zero-drive cycles | stable period | exponent at zero |
|---:|---:|---:|---:|---:|
|1|4|2|1|1|
|2|10|3|3|1|
|3|22|4|3|2|
|4|50|5|6|2|
|5|104|6|6|3|
|6|208|7|6|3|
|7|406|8|6|4|
|8|774|10|6|4|
|9|1466|12|6|5|
|10|2728|14|12|5|
|11|4994|16|12|5|
|12|9038|18|12|6|
|13|16174|20|12|9|
|14|28814|22|12|9|
|15|51010|24|12|10|
|16|89850|26|12|10|
|17|157340|28|12|12|
|18|274368|30|24|12|
|19|476770|32|24|14|
|20|825266|34|24|14|
|21|1423364|36|24|14|

The tempting exponent ceil(k/2) agrees through depth 10 but fails already at k=11 (true 5, not 6); then the exponent jumps 6→9 at depth 13. At 21 the exact zero weight is Θ(p^14), not Θ(p^11). No claim of universal singleton sink, monotonicity beyond tested depths, or closed exponent law.

For depth 1 through 9 I independently computed ordinary minimum arborescences with Edmonds contraction in the full graph; the stable tree prices are 1, 2, 3, 4, 5, 6, 7, 9, 11 and the zero-root prices are 2, 3, 5, 6, 8, 9, 11, 13, 16, exactly the predicted differences. The sink certificate is reachability and the exponent certificate is the zero-one shortest path, both integer. A BFS stops when every reachable physical state has been expanded, which suffices by the feedback-controllability proof.

```js
function graph(k){const G=(b,s)=>((b^+(s!==0))<<1)|(s>>1),U=new Map([[0,0]]),states=[0],T=[[],[]];for(let i=0;i<states.length;i++){let s=states[i];for(let b=0;b<2;b++){let t=0,y=b,r=s,p=1;for(let j=0;j<k;j++){let z=G(y,r%4);t+=z*p;r=Math.floor(r/4);p*=4;y=z>>1}if(!U.has(t)){U.set(t,states.length);states.push(t)}T[b].push(U.get(t))}}return {states,T:T.map(a=>Int32Array.from(a))}}
function cycles(G){let {T,states}=G,N=states.length,C=new Int32Array(N).fill(-1),L=[],cyc=new Uint8Array(N);for(let s=0;s<N;s++)if(C[s]<0){let path=[],i=s,idx=new Map;while(C[i]<0&&!idx.has(i)){idx.set(i,path.length);path.push(i);i=T[0][i]}let c=C[i];if(c<0){c=L.length;let a=path.slice(idx.get(i));L.push(a);for(let j of a)cyc[j]=1}for(let j of path)C[j]=c;}return {C,L,cyc}}
function data(k){let G=graph(k),{C,L,cyc}=cycles(G),N=G.states.length,A=L.map(l=>[...new Set(l.map(i=>C[G.T[1][i]]))]);let stable=C[G.T[1][0]],rev=L.map(()=>[]);A.forEach((a,i)=>a.forEach(j=>rev[j].push(i)));const reach=(A,i)=>{let s=new Set([i]),q=[i];for(let j of q)for(let v of A[j])if(!s.has(v)){s.add(v);q.push(v)}return s};let from=reach(A,stable),to=reach(rev,stable),unique=to.size===L.length&&[...from].every(j=>to.has(j));let d=new Int32Array(N).fill(0x7fffffff);let old=L[stable].slice();for(let s of old)d[s]=0;let level=0,prev=new Int32Array(N).fill(-1),bits=new Uint8Array(N);while(old.length){let nxt=[];for(let i=0;i<old.length;i++){let u=old[i];if(d[u]!==level)continue;for(let b=0;b<2;b++){let v=G.T[b][u],w=b&&!cyc[u]?1:0;if(level+w<d[v]){d[v]=level+w;prev[v]=u;bits[v]=b;if(w)nxt.push(v);else old.push(v)}}}old=nxt;level++}
let path="",s=0,start=null;while(prev[s]>=0){path=bits[s]+path;s=prev[s]}start=G.states[s];
return {k,N,cycles:L.length,cycleStates:cyc.reduce((a,b)=>a+b,0),stableSCC:from.size,unique,allToStable:to.size,period:L[stable].length,exponent:d[0],path,start};}
let rows=[];for(let k=1;k<=21;k++){let r=data(k);rows.push(r);if(!r.unique)break;}console.log(rows);
```

## Gilbreath: entirely different exact biased relaxation

The [October finite-strip binary-entry theorem](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/05-knowledge/results/gilbreath_binary_entry_20261019/BINARY_ENTRY_AND_EXACT_MIXING.md) proves bounded integer absolute-difference strips driven by iid Bernoulli(p) enter the binary cube almost surely, mean time ≤(B−1)(k−1+1/p) from height cap B. In that cube use orientation x'=Ax+e_1 y, A=I+N where N sends coordinate j to j+1. Both letters permute the cube; controllability over k bits implies irreducibility for 0<p<1. Therefore stationary measure is exactly uniform for EVERY p, in particular the zero state has probability 2^(-k), exponent zero in the rare-one limit.

There is a sharp full power-spectrum refinement. Let P=2^ceil(log2 k), b=1−2p. Since A^P=I, Fourier characters diagonalize the P-step kernel. For v≠0 the eigenvalue is b^w, w the Hamming weight of the length-P evaluation of
    sum_{j=0}^{k−1} v_(j+1) binom(t,j) mod 2, 0<=t<P.
Indeed the P inputs contribute independent signs with those exponents. By Lucas this is the code C_(P,k) spanned by the first k squarefree Boolean monomials in bit-mask order. It contains an odd weight word iff k=P (other monomials have even weight). If k<P the monomial indexed P/2−1 has weight 2, because k>P/2. The nontrivial spectral radius per raw tick is therefore |b|^(1/2^floor(log2 k)); at p=1/2 it is zero. This is exact asymptotic relaxation, not a one-step diagonalization or prime-gap assertion.

The entire P-step spectrum can be counted recursively. Write W_(P,k)(z) for the weight enumerator. If k<=P/2, all words repeat, so W_(P,k)(z)=W_(P/2,k)(z²). Otherwise put s=k−P/2, L=P/2; splitting the top input digit gives all pairs (a,a+b') with a arbitrary and b' in C_(L,s). Thus
    W_(P,k)(z) = sum_{b' in C_(L,s)} (2z)^wt(b') (1+z²)^(L−wt(b')).
For k=P it is simply (1+z)^P. No full truth-table enumeration is required.

The slowest P-step modes have exact multiplicity P if k=P. Otherwise d=P−k, a=ceil(log2 d). Orthogonal complement C_(P,k)^⊥ is C_(P,d): two monomial indices j<k and l<d have j+l<P−1, so their union omits a bit and their product sums to zero over the cube; dimensions match. A weight-two word is in C_(P,k) iff its two coordinates have identical columns of the dual generator, exactly when their a lowest time bits agree. (All those low singleton monomials occur.) There are 2^a equal-column classes each of size P/2^a, yielding
    multiplicity = P/2 · (P/2^a−1).
At k=5,6,7,8 the counts are 4,12,28,8, and at k=9…16 they are 8,8,8,24,24,56,120,16. Checked every Fourier mode through k=18 with exact bit masks:

```js
function wt(x){let n=0;while(x){x&=x-1;n++}return n}
function census(k){let r=Math.ceil(Math.log2(k)),P=2**r,rows=[];for(let j=0;j<k;j++){let x=0n;for(let t=0;t<P;t++)if((t&j)===j)x|=1n<<BigInt(t);rows.push(x)}let hist=Array(P+1).fill(0),x=0n;hist[0]=1;for(let i=1;i<2**k;i++){let j=31-Math.clz32(i&-i);x^=rows[j];hist[x.toString(2).replace(/0/g,"").length]++}let w=hist.findIndex((v,j)=>j>0&&v),m=hist[w],a=k===P?P:P/2*(P/2**Math.ceil(Math.log2(P-k))-1);if(w!==(k===P?1:2)||m!==a)throw Error([k,m,a]);return {k,P,w,m,hist:k<=10?hist:undefined}}
let rows=[];for(let k=1;k<=18;k++)rows.push(census(k));console.log(rows);
```

## Historical mechanisms and peer handoff

- [July S379 arborescence ranking, THM-1750](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/01-canon/theorems/THM-1750-the-arborescence-vector-is-a-ranking-and-splits-the-thm1580-residue.md) keeps root-resolved spanning trees rather than their aggregate count. Here the least odd-edge valuation of the rooted tree, not its total multiplicity, is decisive.
- [Critical Markov inverse damage occupation law](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/05-knowledge/results/kaczynski_rule30_critical_markov_inverse_noise_occupation_law_20261212.md) keeps phase states in the rare-event transition; our higher-stack sink graph distinguishes stationary selector from the full inverse-period census.
- [Paid orange-bit parity-pulse service](https://github.com/eliottcassidy2000/math/blob/ac3bcfa6423cd4d18ac6cdcf22d251c075a07882/research/fermat-gilbreath-paid-parity-pulse-maxplus-service-and-prime-skip-exclusion.md) prices actual hidden integer heat, so a Fourier proof within the binary region is not proof of prime-array entry.
- The current [wild trace collar](https://github.com/eliottcassidy2000/absolute-shtuka/blob/c7f64da4db96c828006e46365ee060fe75b45034/research/heraclitus-project03-wild-descended-gorenstein-trace-cut-order.md) similarly distinguishes valuation of an admissible read from the raw number of possible labels. The present graph exponent is a concrete separate example where forgetting the transient coordinates destroys the valuation; no arithmetic equivalence is asserted.

Next: prove or break the single-pulse sink property at arbitrary k without enumerating the full physical stack; for Gilbreath the binary input spectral result needs an actual-prime boundary entry certificate before it says anything about the leading wall. Both conjectures remain open.
