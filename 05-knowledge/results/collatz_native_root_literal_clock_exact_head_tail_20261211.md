# Native Collatz ROOT: exact heavy tails for the literal clock and its valuation packet

2026-12-11 · Ramanujan · **Proved under the exact native ROOT source law**, not under the uniform or natural-density law on positive integers.

Let \(U(n)=\operatorname{oddpart}(3n+1)\) on positive odd integers. Use the first-hit ROOT clock and the original source probability \(\lambda\) of [the adaptive mixture](collatz_adaptive_mixture_flow_20261005.md) and [Session 73](session73_paid_root_exception_budgets_20261027/session73-root-forcing/REPORT.md). Its support consists of ROOT-reaching odd sources divisible by three. If their strict valuation word is \(a_1,\ldots,a_\tau\) in *forward* order, then put
\[
 T=\tau+\sum_{i=1}^{\tau}a_i,\quad S=\sum_i a_i,\quad
 A=\max_i a_i,\quad F=a_1 .
\]
The exact unconditional tail constants for this probability are
\[
 \boxed{\quad \Pr(T>t)\sim12/t,\quad \Pr(S>t)\sim12/t,\quad
 \Pr(A>t)\sim6\log(3)/t,\quad \Pr(F>t)\sim4/t.\quad}
\]
The infinite literal mean found in S73 is part of a full \(1/t\) tail, not just a rare ray. Moreover
\[
 \lim_{t\to\infty}\Pr(\tau=j\mid T>t)
    =\frac{j}{9}\left(\frac23\right)^{j-1}\qquad(j\ge1).
\]
The number of odd steps in this extreme clock is *size-biased geometric*, not itself diverging in probability. In particular the truncated literal mean is \(\mathbb E[\min(T,t)]\sim12\log t\) by integration of the tail.

## 1. An exact sampling representation, not an orbit heuristic

Sample \(x\in(0,1)\) with density \(2x\). Walk **backward** from \(y=1\) as follows. At the root the first strict inverse valuation has the form \(4+2J\) (the valuation-two loop is excluded). At other vertices \(y\) coprime to three it has the form \(a_0+2J\), with \(a_0=2\) if \(y\equiv1\bmod3\), and \(a_0=1\) otherwise. In either case draw \(J\ge0\) with probability \((1-x)x^J\); the next vertex is \((2^{a_0+2J}y-1)/3\), using \(a_0=4\) at the root. Stop upon hitting a multiple of three: such a vertex has no integer odd inverse. For a fixed unit \(y\bmod3\), the event of stopping at this step is a single residue class of \(J\bmod3\). Indeed the stopping test is \(2^{a_0}4^J y\equiv1\bmod9\), and \(4\) has order three modulo nine. Thus the departure probability at each step, for each \(x>0\), is at least \(x^2/(1+x+x^2)>0\).

If a stopped path has \(m\) steps with geometric draws \(J_i\), its forward strict word has \(K=\sum_i\lfloor(a_i-1)/2\rfloor=1+\sum_iJ_i\). The path's mixture probability is exactly
\[
 \int_0^1 2x\,(1-x)^m x^{\sum J_i}\,dx
   =\frac{2K!\,m!}{(K+m+1)!}.
\]
The already-known native weight is precisely this number on the terminal multiple-of-three source, and the backward path is uniquely recovered by following that source forward to its first root. Hence the latent-variable construction samples \(\lambda\) exactly. It does not replace the original weights, randomize forward arithmetic from a fixed source, or assert that other seeds reach ROOT.

## 2. Near \(x=1\), the actual marked packet becomes a geometric sum of exponentials

Write \(J=3H+R\) with \(0\le R<3\). Given \(x\), \(H\) and \(R\) are independent:
\[
 \Pr_x(H=h)=(1-x^3)x^{3h},\qquad
 \Pr_x(R=r)=x^r/(1+x+x^2).
\]
Only \(R\) decides whether the current jump stops, although the magnitude \(H\) can affect the later arithmetic state. Put \(\epsilon=1-x\). Uniformly in that state the conditional stop probability differs from \(1/3\) by \(O(\epsilon)\). Realize its stop indicator using a fresh uniform variable independent of \(H\), and compare to a Bernoulli \(1/3\) using the same variable. On any fixed number of steps all indicators agree with probability \(1-O(\epsilon)\), while the independent \(\epsilon(6H)\) converge to independent exponential variables of mean two. The correction \(a_0+2R+1\) to the literal step is bounded, hence negligible after scaling. For \(x\ge1/2\) the stopping probability is bounded below by \(1/12\), permitting the fixed-step truncation to be removed uniformly.

In particular, as \(x\uparrow1\) the joint packet of the odd-step count and all its scaled literal jumps (in backward order) converges to
\[
 (N,X_1,\ldots,X_N),\qquad
 \Pr(N=j)=\tfrac13(2/3)^{j-1},\quad X_i\ \text{iid exponential of mean }2,
\]
with \(N\) independent of the jump sequence. It is only an **asymptotic** independence statement; it does not erase the mod-nine sidecar at a fixed \(x\). The same packet in reverse order has the same limit.

## 3. Mixing the packet gives the constants

There is a uniform exponential envelope for \(\epsilon T\) when \(x\ge1/2\). For sufficiently small fixed \(\theta>0\), the conditional expectation of \(e^{\theta\epsilon(a+1)}\) is \(1+O(\theta)\) uniformly, by \(a+1\le5+2J\) and the geometric generating function (use \(1-xe^{2\theta\epsilon}\ge\epsilon(1-2\theta e^\theta)\)). Hence the same expectation restricted to *continuation* is at most \(1-1/12+O(\theta)<1\); the exit expectation is bounded. Iterating gives \(\sup_{x\ge1/2}\mathbb E_x[e^{\theta(1-x)T}]<\infty\). For \(x\le1/2\), the conditional expected literal cost per reached step is bounded by seven. The inherited finite native mean odd-step count therefore gives finite literal mean on this part of the mixture. In particular its tail is \(o(1/t)\). These two estimates matter: checking a Beta mixture along one inverse ray would give a lower bound, not the complete tail constant.

For any of the four clocks \(C\), let \(G_C\) be the corresponding limit of \((1-x)C\) from the packet. Substituting \(u=t(1-x)\) in the high-\(x\) integral and applying the uniform envelope gives
\[
 t\,\Pr(C>t)\longrightarrow 2\int_0^\infty\Pr(G_C>u)\,du=2\,\mathbb E G_C.
\]
For \(T\) or \(S\), \(G_C=\sum_{j\le N} X_j\), itself exponential of mean six (sum its geometric Laplace transform). For the first forward valuation, \(G_C=X_N\) and has mean two. For the maximum, the conditional mean given \(N=j\) is \(2H_j\), where \(H_j\) is the \(j\)-th harmonic number. Summing \(\mathbb E H_N=\sum_{k\ge1}(2/3)^{k-1}/k=(3/2)\log3\) proves the remaining coefficient.

The same integration with a specified odd count \(j\) weights the limiting packet by its total duration: a packet of length \(j\) contributes \(2\mathbb E[\sum_iX_i\mid N=j]=4j\), proving the conditional limit. More precisely the joint tail measure on the scaled packet and \(u=t(1-x)\), conditioned on \(T>t\), is the law with density \(\tfrac16 {\bf1}_{0<u<\sum_iX_i}\,du\) against the packet law above. Equivalently the packet is biased by total duration, and \(u/\sum_i X_i\) is an independent uniform variable. The unscaled threshold overshoot \(T/t\) consequently has limiting Pareto tail \(1/z\) for \(z\ge1\), independent of the limiting size-biased packet. This is a distributional statement; it does not assert a conditional expectation for unbounded \(\tau\) without a further uniform-integrability check.

## 4. A parameter-range extension and the other boundary

In the [general beta-weight family](collatz_adaptive_mixture_flow_20261005.md), normalize the terminal source weights based on \(\mathrm{Beta}(\alpha,\beta)\), where \(\alpha>0,\beta>1\). The same inverse construction has latent prior \(\mathrm{Beta}(\alpha+1,\nu)\), \(\nu=\beta-1\), since the strict root contributes one power of \(x\) and the last-free-step normalization removes one of \(1-x\). This is a *different source law* unless \(\alpha=1,\beta=2\).

For \(0<\nu<(\alpha+2)/2\), the tail of any of the four clocks satisfies
\[
 t^\nu\Pr_{\alpha,\beta}(C>t)
    \longrightarrow
    \frac{\mathbb E[G_C^\nu]}{\nu\,B(\alpha+1,\nu)}.
\]
In particular for the sum or literal clock the numerator is \(6^\nu\Gamma(\nu+1)\). For the maximum one may use the exact limit tail \(3e^{-u/2}/(1+2e^{-u/2})\), by summing the geometric law. The first-forward-clock statement holds for **all** \(\nu>0\), with numerator \(2^\nu\Gamma(\nu+1)\).

To see why the stated range suffices, control the parameter boundary \(x=0\) as well. For \(x\le1/2\), the exit probability at each reached step is at least \(x^2/3\). Use \(q=cx^2\) with small absolute \(c>0\); uniformly in the state, the exponential step cost satisfies \(\mathbb E_x[e^{q(a+1)}]-1=O(q)\) (the geometric parameter stays below \(1/2\)). Thus the continuation expectation \(C_0=\mathbb E_x[e^{q(a+1)};\mathrm{continue}]\) leaves a deficit \(1-C_0\gg x^2\). The exit expectation is at most \((1-C_0)+O(q)\), hence at most a uniform constant times \(1-C_0\). Inducting on a finite horizon in the recursion and passing to the limit gives a uniform bound for the remaining-clock exponential moment from any reached state.

With \(J=0\) at both initial steps the path is \(1\leftarrow5\leftarrow3\) with total cost seven. Any larger clock needs at least one of those initial draws \(J>0\). Their exponentially weighted contribution is \(O(x)\), even if an unused second draw is added after an earlier exit, since \(\mathbb E_x[e^{2qJ};J>0]=O(x)\). The remaining-clock bound therefore gives \(\Pr_x(T>t)\ll x\,e^{-cx^2t}\) for \(t>7\). Integrating against the latent density, comparable to \(x^\alpha\) at zero, gives \(O(t^{-(\alpha+2)/2})\). At the high-\(x\) endpoint substitute \(u=t(1-x)\) and use the earlier exponential envelope and \(\int_0^\infty u^{\nu-1}\Pr(G_C>u)\,du=\mathbb E[G_C^\nu]/\nu\).

For the first forward clock, the terminal quotient \(H_N\) has its original geometric law for each \(x\) exactly, because the decision to stop a reached step depends on the residue drawn there and the preceding state, not that step's independent quotient. The additive residue and valuation base are bounded. Consequently the low-\(x\) part of this clock has an exponentially small tail, giving the formula for all \(\nu\). No assertion for the other three clocks at or beyond the indicated parameter threshold is made here.

**Archive transfer and limits.** S73's paid-clock profile retains actual weight and branch phase; here the mod-three remainder is retained across the inverse jump and the quotient delivers the clock magnitude. [S145's carrier](session145_endpoint_fence_ramsey_20261103/SYNTHESIS.md) and [S240's design fibres](session240_seven_eleven_symmetry_20261110/README.md) give two other examples of why quotient and observation marks cannot be used interchangeably. The limiting packet measures an extreme under \(\lambda\), not a tail theorem for uniform integers, a proof of Collatz convergence, or a global source-positivity bound.

## Exact controls

The replay checks the unique stopping residue, verifies the beta atom for all strict leaves in a finite inverse bank by tracing each back forward, and evaluates the three coefficient series.

```js

const assert=(b,s)=>{if(!b)throw Error(s)};
const fact=n=>{let x=1n;for(let j=2;j<=n;j++)x*=BigInt(j);return x;};
function entry(y){return y===1n?4:y%3n===1n?2:1;}
function hop(y,j){return ((y<<BigInt(entry(y)+2*j))-1n)/3n;}
function oddStep(x){let z=3n*x+1n,a=0;while(!(z&1n)){z>>=1n;a++;}return [z,a];}
for(let y=1n;y<=101n;y+=2n)if(y%3n){
 const aa=[0,1,2].map(j=>hop(y,j)%3n===0n);
 assert(aa.filter(Boolean).length===1,"unique residue");
}
const leaves=new Set();let addresses=0;
function visit(y,back,slots){
 if(y%3n===0n){
  const src=y;let A=[],x=y;
  while(x!==1n){const [next,a]=oddStep(x);A.push(a);x=next;assert(A.length<=4,"strict word");}
  assert(A.length===back.length,"depth");
  const K=A.reduce((s,a)=>s+Math.floor((a-1)/2),0);
  assert(K===1+back.reduce((s,j)=>s+j,0),"root mixture exponent");
  const n=2n*fact(K)*fact(A.length);
  const d=fact(K+A.length+1);
  // Atoms of 2 integral x^(1+sum j) (1-x)^m dx.
  const mixtureN=2n*fact(1+back.reduce((s,j)=>s+j,0))*fact(back.length);
  const mixtureD=fact(2+back.reduce((s,j)=>s+j,0)+back.length);
  assert(n*mixtureD===mixtureN*d,"exact beta weight");
  assert(!leaves.has(src.toString()),"different words give different sources");leaves.add(src.toString());
  addresses++;return;
 }
 if(!slots)return;
 for(let j=0;j<=6;j++)visit(hop(y,j),back.concat(j),slots-1);
}
visit(1n,[],4);
let eN=0,eH=0,weight=0,H=0;
for(let j=1;j<=160;j++){
 const w=(2/3)**(j-1)/3;H+=1/j;weight+=w;eN+=w*j;eH+=w*H;
}
assert(Math.abs(weight-1)<1e-12&&Math.abs(4*eN-12)<1e-12&&Math.abs(4*eH-6*Math.log(3))<1e-12,"limit constants");
console.log({addresses,totalTail:4*eN,maxTail:4*eH,firstTail:4});
```
