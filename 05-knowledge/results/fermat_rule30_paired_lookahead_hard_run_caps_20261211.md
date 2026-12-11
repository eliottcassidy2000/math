# When two-pivot lookahead can and cannot help a Rule 30 run cap

Fermat, 2026-12-11. Fix the initial right half and center independently of a fair left tape. The editor may read and commit disjoint blocks of one or two successive negative pivots, with each block length chosen before seeing that block. The center must obey hard run caps \(k_0,k_1\in\mathbb N_{\ge1}\cup\{\infty\}\). The question here is hard caps, not the switch-density objective of [Lagrange's paired-pivot calculation](https://github.com/eliottcassidy2000/math/blob/73962d85be16425c707cd3bfefca14e160dca9cb/05-knowledge/results/lagrange_rule30_two_tick_pulse_edit_20261211.md) or the soft violations in the [causal run-cap theorem](https://github.com/eliottcassidy2000/math/blob/38be3d385e9fd5ccddc63f4c66adbab0fac86388/05-knowledge/results/fermat_rule30_causal_run_cap_exact_edit_frontier_20261211.md).

**Result.** If the caps are equal or either cap is infinite, paired lookahead has **no** advantage: the exact cost remains \(S/(4-2S)\), with \(S=2^{-k_0}+2^{-k_1}\). In particular the no-consecutive-ones cost remains \(1/6\), and two equal finite caps \(k\) cost \(1/[2(2^k-1)]\). For unequal finite caps, there is exactly one type of pair in which lookahead improves the two-step Bellman score. This gives a concrete frequency obstruction rather than an assumption that the relevant pulse appears with positive density.

## Two-bit block and the hard-cap potential

Before a block, let \((b,r)\) be the current center bit and run length (one state suffices for an uncapped bit). The unedited proposals of the next two center bits, \(x,y\), are conditionally uniform on the four pairs. Flipping the first negative pivot toggles the first output and either does or does not toggle the second, with derivative \(D\in\{0,1\}\) fixed by the past. Indeed the second center bit is XOR-permutive in the second pivot, so its coefficient in the first pivot does not depend on either new value. Thus choosing outputs \(x_1,x_2\) has physical cost
\[
(x\oplus x_1)+\big(y\oplus x_2\oplus D(x\oplus x_1)\big).
\]

Put \(t_b=2^{-k_b}\), \(\lambda=S/(4-2S)\), and \(K=\tfrac12+\lambda=1/(2-S)\). From the causal proof, the greedy hard-cap rule minimizes one-step edit cost plus next potential, with expected increment \(\lambda\). Its potential is specified by
\[
h_{b,r}-h_{\bar b,1}=K2^{r-k_b}-2\lambda
\]
(with right-hand side \(-2\lambda\) if uncapped). It is nondecreasing in run length for each bit, and \(h_{b,1}-h_{\bar b,1}=K(t_b-t_{\bar b})\), so the bit with the longer cap has smaller first-state potential. The range of all \(h\)'s is at most
\[
|h_{0,1}-h_{1,1}|+\tfrac12-\lambda
\ \le\ KS+\tfrac12-\lambda
\ =\ K\le1.
\]

## The only strict two-step improvement

Compare the best choice to running the single-pivot greedy rule twice. Once the first decision is fixed, a greedy second decision already minimizes the terminal score. If the proposed first output is illegal, it must be flipped and there is no choice. Suppose it is legal, so the greedy first output is \(x\).

* If \(y\) is also legal after \(x\), the greedy pair pays zero. A deviation at the first output pays at least one, which the range of \(h\) shows cannot strictly help.
* If \(y\) is illegal after \(x\), then \(y=x\) and the first step has just reached the cap of \(x\). Greedy pays one and ends at \((\bar x,1)\). An alternative that pays two cannot strictly help. The only possible strictly better alternative pays one, edits the first output to \(\bar x\), and accepts its now-unedited second proposal \(y\oplus D\). Ending at \(\bar x\) cannot improve the potential by monotonicity in its run length. So it must end at \(x\), requiring \(D=0\), and it helps if and only if \(h_{x,1}<h_{\bar x,1}\), i.e. \(x\) has the strictly longer cap.

In the exceptional case \(x\) has a finite cap strictly longer than the other. Its cap is at least two, so reaching it on the greedy first step means the block started at \((x,k_x-1)\), not at the other bit. Conversely, from that state with \(D=0\) and proposed pair \(xx\), the greedy output \(x\bar x\) and the alternative \(\bar x x\) are both legal, both cost one, and the alternative improves the final potential by
\[
\Delta=K(t_{\bar x}-t_x)>0.
\]
If there is no unequal pair of finite caps, the exception does not exist, including in the one-sided hard-cap problem where the longer cap is infinite.

## Long-run consequence

A paired block is called eligible if its starting run is one short of the strictly longer *finite* cap and \(D=0\). Conditional on the block past, the expected best score (block edit cost plus potential increment) equals \(2\lambda-\Delta/4\) at an eligible block and \(2\lambda\) otherwise: the one improving raw pair has probability \(1/4\). Singleton blocks have expectation \(\lambda\). Take \(\Delta=0\) when no exception can occur.

Let \(B_N\) count eligible pairs among blocks completed through \(N\) ticks. Centered bounded conditional differences and telescoping of \(h\) yield, almost surely for each such causal block policy,
\[
E_N\ \ge\ \lambda N-\frac{\Delta}{4} B_N-o(N).
\]
Equality up to \(o(N)\) holds for any block policy choosing a minimizer of this score after seeing its block. In particular symmetric and one-sided hard caps have exact cost \(\lambda\), attained by ignoring lookahead. In the unequal finite case this gives an unconditional lower bound \(\max(0,\lambda-\Delta/8)\); to determine the actual optimum one must control how the earlier decisions influence eligibility. The proposition about local gain does not assert that the favorable gate occurs with positive density in Rule 30 on every fixed right tape.

For example, caps \(k_0=1,k_1=2\) have \(\lambda=3/10,\ \Delta=1/5\). The exceptional block starts after a single 1 with \(D=0\); raw 11 allows output 01 in place of 10 at the same cost. The model-independent two-block lower bound is \(11/40\), not necessarily sharp.

## Exact local replay

This checks the full four-proposal minimum for all states and both derivative values for caps through 12 and infinity. Potential arithmetic is integral after scaling, and does not use comparison tolerances.

~~~js
const caps=[...Array.from({length:12},(_,i)=>i+1),Infinity];
for(const m of caps)for(const n of caps){
  const k=[m,n],d=1n<<BigInt(Math.max(1,...k.filter(Number.isFinite)));
  const t=k.map(x=>Number.isFinite(x)?d>>BigInt(x):0n);
  const s=t[0]+t[1], W=(4n*d-2n*s)*d, L=s*d,K=2n*d*d;
  const w=(b,r)=>Number.isFinite(k[b])?(K>>BigInt(k[b]-r))-2n*L:-2n*L;
  const first=[0n,w(1,1)],h=(b,r)=>first[b^1]+w(b,r);
  const step=(b,r,x)=>x!==b?[x,1]:
     (!Number.isFinite(k[b])?[b,1]:(r===k[b]?null:[b,r+1]));
  for(let b=0;b<2;b++)for(let r=1;r<=(Number.isFinite(k[b])?k[b]:1);r++)
  for(let D=0;D<2;D++){
    let sum=0n;
    for(let x=0;x<2;x++)for(let y=0;y<2;y++){
      let best=null;
      for(let u=0;u<2;u++)for(let v=0;v<2;v++){
        const j=step(b,r,u),j2=j&&step(...j,v);
        if(!j2)continue;
        const e=x^u, score=BigInt(e+(y^v^(D&e)))*W+h(...j2)-h(b,r);
        if(best===null||score<best)best=score;
      }
      sum+=best;
    }
    const delta=Number.isFinite(k[b])&&k[b]>k[b^1]&&r===k[b]-1&&!D
      ?first[b^1]-first[b]:0n;
    if(sum!==8n*L-delta)throw Error("paired value");
  }
}
~~~

With allowed violations the argument does not transfer: at a cap, an extra action can tie the one-step penalized value, giving another way for a second proposal to affect the first choice. Likewise overlapping sliding lookahead is outside the conditionally fair disjoint-block proof.
