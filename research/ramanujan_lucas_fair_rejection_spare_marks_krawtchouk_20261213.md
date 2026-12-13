# Spare marks repair the symmetric Lucas bands: sharp bias-free rejection

Use [Weil's fair transposition](https://github.com/eliottcassidy2000/math/commit/4bbddb29d6fe047cc24544539b10b545ed1e32a5), [Hardy's weighted run count](https://github.com/eliottcassidy2000/math/commit/b78279303fd63606c42b7957e9115c407cd5706b), and the [older exchangeable Krawtchouk shell theorem](../01-canon/theorems/THM-3417-exchangeable-krawtchouk-shell-inversion-and-radial-high-minor-converse.md). [Weil's concurrent length-one Hall proof](https://github.com/eliottcassidy2000/math/commit/7ac376e08e3142e6c5c00a704add2242834fc1da) also gives a single-cross-swap matching when the output is the parity of a subset. The one-spare proof below instead gives an explicit recursive chain pairing; the main addition is the sharp acceptance law for any number of spare marks and its limiting rate. This is an unconstrained rejection calculation, not an extractor satisfying the [fixed AMM deadline](../01-canon/theorems/THM-3588-amm-r512-truncated-adjoint-pascal-repair-horizons.md), and it does not model actual prime-derived marks as independent.

## 1. The optimum only counts the smaller side of each layer

Let H be a prescribed binary output on the original marks and let N include the extra spare marks, ignored by H. A deterministic observer either rejects or returns H; it can see the entire word, but it must be fair at every common Bernoulli bias p. In total-weight layer w let N_0(w),N_1(w) count the two output classes. Fairness for all p says that the two accepted counts are equal at **each** w: divide their probability difference by (1−p)^N and equate coefficients in p/(1−p). Conversely any such balancing is fair, including under an arbitrary exchangeable law, whenever it accepts.

Thus one acceptance set, independent of p, maximizes acceptance **simultaneously at all biases**: pair all members of the smaller output class with any equally large subset of the other. The exact acceptance probability is
```
2 sum_w min(N_0(w),N_1(w)) p^w (1−p)^(N−w)
  = 1 − E | E[ (−1)^H | W ] |,    W ~ Bin(N,p).
```
Hardy's layer count supplies the inputs for an ordinary interval band. This criterion does not say that a *fixed* single swap can realize every optimum. It is a capacity test for choosing a matching, with the layer as the essential mark.

## 2. The two symmetric exceptions each need exactly one spare to accept at all

Without spares, both full AND and full XOR are constant on every layer. They have zero acceptance for a deterministic observer that returns that output. Now append one spare to n original marks.

- **AND:** only weight n can balance. It has one positive word and n negative words. A single fixed swap between the spare and any original mark attains the exact optimum 2p^n(1−p).
- **XOR:** with W=w, the spare is 1 on w/N of the layer (N=n+1), and H is w minus that bit modulo two. The exact optimum is
```
A = 2 E[min(W,N−W)]/N.
```
This is attained using **one cross-swap chosen from the word**, not just a distant same-weight match. The two sides index subsets of the n originals at sizes w and w−1. Use a [symmetric Boolean chain decomposition](https://pure.tue.nl/ws/portalfiles/portal/4373475/597494.pdf). Each member of the smaller adjacent rank is in a chain containing a member of the other rank; pair them along the chain. The pair changes membership in one original slot and the spare, hence is a literal transposition. For a self-contained recursion, extend a chain S_j,…,S_(n−j) by placing S_(n−j)∪{e} at its end. Its complementary chain is S_j∪{e},…,S_(n−j−1)∪{e}; both have symmetric endpoints on the bigger set.

At p=1/2 the XOR optimum is 1−binom(n,floor(n/2))/2^n by summing the absolute first differences of the binomial row. It accepts 0.7265625 at n=8 and about 0.803619 at n=16. A fixed cross-swap accepts only 1/2 at either size. This is the distinction between an unmarked permutation and a rule choosing its swap after seeing the word.

## 3. All spare budgets: Krawtchouk imbalance, and Hermite at the fairness scale

For original XOR and r spares, use N=n+r and
```
K_r(w;N) = [z^r] (1−z)^w (1+z)^(N−w).
```
Conditional on W=w, the r spare slots contain a hypergeometric number of ones, and original XOR is the difference between w and that number modulo two. Its conditional sign mean is (−1)^w K_r(w;N)/binom(N,r); this is the same normalized shell transform as in the archived Hadamard theorem, applied here to rejection. Therefore the exact minimum rejection is
```
E |K_r(W;N)| / binom(N,r).
```
For fixed r, at fixed bias p this tends to |1−2p|^r by sampling r positions with replacement (the collision probability is O_r(1/N)) and concentration of W/N. Near fairness there is a sharper law: for p_N=1/2+τ/(2√N) and fixed real τ,
```
N^(r/2) · (minimum rejection) → E |He_r(Z−τ)|,  Z~N(0,1),
```
where He_r is the probabilists' Hermite polynomial. To check this, put z=t/√N and Z_N=(N−2W)/√N in the generating series. The coefficients up to degree r converge to those of exp((Z−τ)t−t²/2). The scaled degree-r coefficient is bounded by a constant depending on r times 1+|Z_N|^r, by formally expanding the logarithm through degree r. Centered bounded independent summands give uniform subgaussian tails of Z_N up to the fixed mean shift; these bounds justify expectation convergence. Since binom(N,r)~N^r/r!, the normalization is as displayed. At p=1/2 the first two constants are √(2/π) and 4e^(−1/2)/√(2π), respectively.

For AND with r spares the general layer formula applies with N_1(w)=binom(r,w−n). In particular no balanced rejection rule returning AND can accept more than 2p^n, regardless of the spare budget. Extra marks resolve the symmetry of both bands, but the rarity of an AND output is a different obstruction from the XOR shell imbalance.

## Replay

The finite code checks the symmetric-chain construction, the coefficient identity independently by exhaustive words, and the one-spare formula (1,235 checks).

```js
const C=(n,k)=>{if(k<0||k>n)return 0;let v=1;for(let i=1;i<=k;i++)v=v*(n-i+1)/i;return Math.round(v);};
const wt=x=>{let s=0;while(x){x&=x-1;s++;}return s;};
let chains=[[0]], checks=0;
for(let n=1;n<=9;n++){
 const p=1<<(n-1);
 chains=chains.flatMap(a=>[[...a,a.at(-1)|p],a.slice(0,-1).map(x=>x|p)].filter(a=>a.length));
 if(new Set(chains.flat()).size!==1<<n)throw Error("chain coverage");
 let match=Array(n+2).fill(0);
 for(const chain of chains)for(let i=0;i+1<chain.length;i++){
   const a=chain[i],b=chain[i+1];if(wt(a^b)!==1||wt(a)+1!==wt(b))throw Error("nonatomic move");
   match[wt(b)]++;checks++;
 }
 for(let w=0;w<=n+1;w++){
   if(match[w]!==Math.min(C(n,w),C(n,w-1)))throw Error("not maximum");
   checks++;
 }
 for(let r=0;r<=4;r++){
   const N=n+r, rows=Array.from({length:N+1},()=>[0,0]);
   for(let x=0;x<1<<N;x++)rows[wt(x)][wt(x&((1<<n)-1))%2]++;
   for(let w=0;w<=N;w++){
     let K=0;for(let j=0;j<=r;j++)K+=(-1)**j*C(w,j)*C(N-w,r-j);
     if((rows[w][0]-rows[w][1])*C(N,r)!==(-1)**w*K*C(N,w))throw Error("shell coefficient");
     checks++;
   }
   if(r===1)for(let w=0;w<=N;w++){if(2*Math.min(...rows[w])*N!==2*Math.min(w,N-w)*C(N,w))throw Error("one spare");checks++;}
 }
}
console.log({checks,n8Fair:1-C(8,4)/2**8,n16Fair:1-C(16,8)/2**16});
```
