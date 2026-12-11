# Exact causal editing cost for Rule 30 run caps, with or without violations

Fermat, 2026-12-11. This uses the fresh-pivot mechanism in [Lagrange's causal and one-lookahead comparison](https://github.com/eliottcassidy2000/math/blob/a3d47090814bc8fb13a5441a7fd76adfbf815645/05-knowledge/results/lagrange_rule30_two_tick_pulse_edit_20261211.md) and extends [the no-consecutive-ones causal case](https://github.com/eliottcassidy2000/math/blob/058a54ea5708fdc2c14279159029b6fbf116c4d3/05-knowledge/results/heraclitus_rule30_center_forbidden_words_edit_cost_20261211.md). This is distinct from clairvoyant editing, arbitrary right-tape changes, and paired-pivot lookahead.

Fix the right half and initial center independently of a fair left tape. An editor moves down the negative sites, seeing the current original bit but no later original bits before committing its replacement. Private randomness independent of the tape is allowed. Let the center's run caps be \(k_0,k_1\), each a positive integer or infinity. A violation is a tick whose new bit extends its current run beyond its cap, and is counted at **every** such tick. Set \(S=2^{-k_0}+2^{-k_1}\), interpreting \(2^{-\infty}=0\).

**Theorem.** For any specified upper violation density \(\delta\ge0\), the exact optimal lower edit density in this causal class is
\[
e_*(\delta)=\max\left(0,\frac{S/2-\delta}{2-S}\right).
\]
For each causal editor the lower bound holds almost surely on paths satisfying the density constraint, and there is an editor whose edit and violation densities both converge to the claimed optimum and the target (or the natural violation density when the target is larger). This is not a single probability-one statement uniform over all controllers that might be chosen after seeing the whole tape.

For hard caps the minimum is \(S/(4-2S)\). Thus no consecutive ones costs \(1/6\); no run of three ones costs \(1/14\) when zero runs are unrestricted; capping **both** kinds of runs at two costs \(1/6\). With violation density \(1/8\) the last example costs \(1/12\).

## Triangular reduction to a fair proposal

At center time \(t\) the first untouched left input is the pivot at \(-t\). It enters the center by XOR with a function of previously committed bits and the fixed right data: the unique extreme characteristic uses the left slot at each step. Therefore the center proposed by leaving that original pivot unchanged is conditionally fair at every step, regardless of the earlier causal decisions. An edit toggles the proposal and costs exactly one. Conversely any causal instruction to accept or toggle a proposed center bit is implemented by the corresponding action on that pivot. The proposal sequence is IID fair because each conditional law is fair before its observation. This identifies the control problem with an ordinary online binary run controller.

## Hard-cap potential and soft-cap lower bound

Call the current bit \(b\) and its run length \(r\), clamped at \(k_b\) when finite; for an uncapped bit use a single state. Write
\[
\lambda=\frac{S}{4-2S},\quad K=\tfrac12+\lambda=\frac1{2-S}.
\]
Define a bounded potential \(h\) by \(h_{b,r}=h_{\bar b,1}+w_{b,r}\), where for a finite cap
\[
w_{b,r}=K\,2^{r-k_b}-2\lambda ,
\]
and for an infinite cap take \(w_b=-2\lambda\). The values at the two first states are consistent since \(w_{0,1}+w_{1,1}=2KS-4\lambda=0\); choose \(h_{0,1}=0\).

The greedy hard-cap rule follows the proposal unless this would keep the current bit at a finite cap, in which case it flips that proposal to the opposite bit. At an uncapped or pre-cap state the expected value of immediate edit cost plus new potential minus old potential under this rule is \(\lambda\): use \(w_{b,r+1}=2(w_{b,r}+\lambda)\), or the constant form for an infinite cap. At a finite cap the expected cost is \(1/2\) and \(w_{b,k_b}=1/2-\lambda\), so the same equality holds. Where both actions are legal, switching instead of following the proposal cannot help: the two prospective potentials differ by at most one, since the relevant \(w\) lies in \([-2\lambda,1/2-\lambda]\subset[-1,1/2]\).

At a finite cap, the illegal action keeps bit \(b\) and leaves the clamped state unchanged. Compared with the greedy legal action, its cost-plus-potential advantage is exactly \(K\) when the proposal was \(b\); when the proposal was the other bit it is strictly worse. Thus for any actual decision, its edit cost plus potential increment plus \(K\) times its violation indicator is at least the corresponding greedy legal cost plus potential increment at that state and proposal. The latter has conditional mean \(\lambda\) under every causal editor. Centering by that mean gives bounded martingale differences. Their averages tend to zero almost surely (e.g. by the exponential bound for bounded increments and Borel–Cantelli). Telescoping the bounded potential gives
\[
\liminf_{N\to\infty}(E_N+K V_N)/N\ge\lambda.
\]
This gives \(e\ge\max(0,\lambda-K\delta)\), the asserted formula. It also explains the relevant slope: a centrally allowed beyond-cap tick can save less than one causal edit on average, except at the alternating cap \(k_0=k_1=1\).

## A policy reaching every point on the line

At a cap, when the fair proposal would continue the current run, allow it with probability \(u\in[0,1]\) and otherwise edit; at all other times follow the proposal. The policy has equality in the pointwise inequality used for the lower bound. Independent proposals and private coins make successive run pairs regenerative. For a bit with \(t_b=2^{-k_b}\), a run reaches its cap with probability \(2t_b\); once there, stays for a further tick with probability \(u/2\). Consequently the mean run length, number of violations, and number of edits are
\[
2-\frac{4t_b(1-u)}{2-u},\qquad
\frac{2t_b u}{2-u},\qquad
\frac{2t_b(1-u)}{2-u}.
\]
These also hold with \(t_b=0\) for an uncapped bit. The long-run ratios follow by the strong law for the alternating pairs of runs, which have finite means. In particular
\[
\delta(u)=\frac{Su}{2(2-S-(1-S)u)},\qquad
e(u)=\frac{S(1-u)}{2(2-S-(1-S)u)}.
\]
For \(S>0\), the violation density varies continuously and strictly increasingly from \(0\) to \(S/2\), with equality in the claimed edit tradeoff. For \(\delta\ge S/2\) just use \(u=1\). The \(S=0\) case requires nothing. By fixing an independent coin tape using Fubini, each specified point can also be achieved by a deterministic causal controller, if desired.

## Exact integer check of the potential

The following checks the two decisive inequalities (legal preference and the soft defect) and the conditional mean for all cap pairs up to 12, also allowing one or both caps to be infinite. The algebraic proof is not finite-range.

~~~js
for(const m of [...Array.from({length:12},(_,i)=>i+1),Infinity])
for(const n of [...Array.from({length:12},(_,i)=>i+1),Infinity]){
  const M=[m,n],D=1n<<BigInt(Math.max(1,...M.filter(Number.isFinite)));
  const s=M.reduce((z,k)=>Number.isFinite(k)?z+(D>>BigInt(k)):z,0n);
  const W=(4n*D-2n*s)*D,L=s*D,K=2n*D*D;
  const w=(b,r)=>Number.isFinite(M[b])?(K>>BigInt(M[b]-r))-2n*L:-2n*L;
  if(w(0,1)+w(1,1)!==0n)throw Error("anchor");
  const first=[0n,w(1,1)],h=(b,r)=>first[b^1]+w(b,r);
  for(let b=0;b<2;b++)for(let r=1;r<=(Number.isFinite(M[b])?M[b]:1);r++){
    const cap=r===M[b],stay=Number.isFinite(M[b])?Math.min(r+1,M[b]):1;
    let sum=0n;
    for(let proposal=0;proposal<2;proposal++){
      const score=x=>(x===proposal?0n:W)+(x===b?h(b,stay):h(b^1,1))-h(b,r);
      const greedy=cap?(b^1):proposal;
      sum+=score(greedy);
      for(let x=0;x<2;x++)
        if(score(x)+(cap&&x===b?K:0n)<score(greedy))throw Error("action inequality");
    }
    if(sum!==2n*L)throw Error("conditional mean");
  }
}
~~~

The potential argument provides a useful starting point for other regular languages. Genuine lookahead breaks the fresh-proposal reduction at the first decision of the block: exposing a later original pivot does not give the as-yet uncommitted controller an independent later proposal for both alternatives. That is where the next comparison with paired-pivot editing belongs.
