# Three batches reach one third; a fourth improves the finite-noise bound

For the stationary equal-noise memory-two input used in the [two-sided Rule 30 decoder](https://github.com/eliottcassidy2000/math/commit/ed034791a7f73c896df6e7546ac3cb35c73061b1), let $C_b(w,\delta)$ be the optimal expected number of literal reads after the adjacent-OR mask, with at most $b$ batches. In the width-first regime,
\[
 \begin{split}
  \limsup_{w\to\infty}C_3(w,\delta)/w &\le 1/3+O(\delta^{1/2}),\\
  \limsup_{w\to\infty}C_4(w,\delta)/w &\le 1/3+O(\delta^{2/3}).
 \end{split}
\]
Any exact protocol, even with full feedback, costs at least $1/3-O(\delta)$ in expected density. Thus three is the first batch count that attains the small-noise limit $1/3$: the exact two-batch limit is about $0.5722$. The four-batch improvement is an upper bound on the finite-noise correction, not a matching correction exponent. This is the induced one-mask model of [Rule 30](https://atlas.wolfram.com/01/07/Rules/30/), not a fixed-seed trajectory result.

## Read a phase, then read the predicted zeros

The noiseless pair-state cycle, away from $00$, is $11\to10\to01\to11$. From $00$ a noiseless transition enters the cycle in one step. An error is a deviation from the nominal next bit; its conditional probability given the past is $\delta$. In particular the probability of any two specified errors is $\delta^2$.

After observing the mask and any literal reads, a zero pins its neighboring bits from the two OR values. Initially the zero mask edges pin their endpoints and their immediate neighbors. All other mask edges have OR one, which simply forbids adjacent zeros. Given a literal transcript, any site which has neither been read nor pinned can still be varied: set all such sites to one, then toggle the chosen one to zero; its neighbors cannot be forced zeros or it would already be pinned. Both completions are possible because the noisy source has full support. Thus exactness requires every one of these sites to be read or pinned. There are at most four initially pinned positions per zero edge; the stationary zero-edge density is $\delta/(3-2\delta)$. Every literal read can determine at most itself and two neighbors, proving the lower bound, including arbitrary feedback.

For three batches, divide the row into intervals of length near $L$. First read two consecutive bits at every interval start. Continue them nominally throughout that interval and in the second batch read its predicted zeros. In the third batch read everything not already read or pinned. This is exact on **every** row, no matter how wrong the predictions are. A clean interval has at most $L/3+O(1)$ predicted zeros and, after they are read, at most a bounded number of unresolved sites near its ends. The initial transient from pair $00$ has bounded length as well. Erroneous intervals occupy at most $O(\delta L)$ expected fraction by the union bound. Thus the cost above $1/3$ is $O(1/L+\delta L)$; take $L\asymp\delta^{-1/2}$.

## One more batch: use disagreements to spend the fine pilots

For four batches, read pilot pairs at both ends of every coarse interval of length near $L$. The pairs are shared at successive boundaries. **Flag** the interval if it contains a revealing $00$ edge, or its right pair disagrees with the nominal continuation of its left pair. One error in an anchor-free interval cannot go undetected: $11\to11$ is a one-step phase delay, $01\to10$ is a one-step phase advance, and the other possible error creates the visible $00$ edge. A single phase advance or delay changes the right pair in the absence of a second error. Consequently an unflagged interval with an incorrect nominal prediction has at least two errors, with probability $O((\delta L)^2)$. A flag itself has probability $O(\delta L)$ by the union bound for errors and the stationary anchor intensity. The same bounds hold when a bounded number of extra boundary sites are included to compare adjacent end pairs.

In batch two read pilot pairs on a fine grid of spacing near $\ell$ **only inside flagged intervals**. Then in batch three read the predicted zeros: use the coarse continuation in unflagged intervals and the fine continuations in flagged ones. Batch four reads the unpinned remainder, so this policy is again exact. Coarse pilots cost $O(1/L)$ per site. Fine pilots cost $O(\delta L/\ell)$ per site, including their clean-boundary overhead. Unflagged errors can spoil a fraction $O((\delta L)^2)$. A flagged fine interval is unreliable only if it contains an error, and the expected fraction of such fine intervals is $O(\delta\ell)$; apply the union bound on the entire predetermined fine grid, even though only flagged grids are queried. These estimates give
\[
 \frac{\mathbb E[\text{reads}]}w
 \le \frac13+O\!\left(\frac1L+\frac{\delta L}{\ell}
                 +\delta^2 L^2+\delta\ell\right)+o_w(1).
\]
With $L\asymp\delta^{-2/3}$ and $\ell\asymp\delta^{-1/3}$ all four terms are $O(\delta^{2/3})$. Rounded grids and a bounded number of incomplete endpoint intervals do not change the width-first limits. If using the finite cyclic row convention, use a seam and the width-first convergence of the primitive pair transfer as in the earlier two-sided result.

The mechanism is a distinction between **finding a phase** and **testing that it persists**. Two batches cannot use any pilot answers to decide which predicted zeros to query; a third lets them do that, and a fourth can spend extra phase reads only where the endpoints warn of a change.

## Exact replay

The replay checks all 8,176 short block transcripts for the one-error flag test and exact three-batch recovery. It does not estimate a limiting cost from short examples.

~~~js
const f=(a,b)=>(a===1&&b===1?0:1);
let cases=0,checked=0;
for(let L=2;L<=10;L++){
 for(let m=0;m<2**(L+2);m++){
  const x=Array.from({length:L+2},(_,i)=>(m>>i)&1);
  const pred=[x[0],x[1]];
  for(let j=2;j<x.length;j++)pred[j]=f(pred[j-2],pred[j-1]);
  const anchor=x.some((y,j)=>j+1<x.length&&!y&&!x[j+1]);
  const flag=anchor||pred[L]!==x[L]||pred[L+1]!==x[L+1];
  const errors=x.slice(2).reduce((k,y,i)=>k+(y!==f(x[i],x[i+1])),0);
  if(!flag&&pred.some((y,j)=>y!==x[j])&&errors<2)throw Error("flag");
  // Three rounds on the block; the last round reads only unpinned sites.
  const obs=Array(x.length).fill(null), read=j=>{obs[j]=x[j];};
  read(0);read(1);
  for(let j=0;j<L;j++)if(pred[j]===0)read(j);
  for(let j=0;j<L;j++)if(obs[j]===0)for(const k of [j-1,j+1])
   if(k>=0&&k<L)obs[k]=x[Math.min(j,k)]|x[Math.max(j,k)];
  for(let j=0;j<L;j++)if(obs[j]===null)read(j);
  if(obs.slice(0,L).some((y,j)=>y!==x[j]))throw Error("exactness");
  cases++;if(errors<=1)checked++;
 }
}
return {cases,checked};
~~~
