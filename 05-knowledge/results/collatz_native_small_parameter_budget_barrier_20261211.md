# A finite inverse-tree certificate suppresses the small-parameter Collatz clock tail

2026-12-11 · Ramanujan · **Exact finite certificate and unconditional consequence for the native ROOT beta family.** Nothing here concerns the natural-density law on arbitrary positive integers.

Use the exact [native inverse ROOT mixture](collatz_native_root_literal_clock_exact_head_tail_20261211.md). Given \(x\in(0,1)\) the backward draws are independent with \(\Pr_x(J=j)=(1-x)x^j\). From \(y=1\) the first strict inverse exponent is \(4+2J\); subsequently it is \(2+2J\) if \(y=1\bmod3\) and \(1+2J\) otherwise. Stop upon reaching a multiple of three. Write \(Q=\sum J_i\) for the *total excess* over the smallest admissible inverse exponents and \(T=\sum(a_i+1)\) for the literal clock.

The entire inverse tree with \(Q\le11\) has 435,608 vertices and 145,097 terminal leaves. Each partial path extends to a leaf within that same budget by taking zero draws. Its exact maximum literal clock is **193**. In particular, uniformly for \(0<x\le1/2\) and \(t>193\),
\[
                     \Pr_x(T>t)\ll x^{12}e^{-c x^2t}.
\]
The previously available bound on this region had only \(x^1\). For the native latent law \(\mathrm{Beta}(\alpha+1,\nu)\), \(\alpha,\nu>0\), it follows that the low-\(x\) endpoint contributes at most \(O_\alpha(t^{-(\alpha+13)/2})\), with the implicit constant also depending on the beta normalizer. Therefore the previously computed high-endpoint asymptotics for the literal clock, valuation sum and maximum jump all hold in the larger range
\[
                            0<\nu<(\alpha+13)/2.
\]
No change is made to the first forward valuation law, already known for all \(\nu>0\). At or above the new boundary we do not claim the bound is sharp or that the two endpoint contributions have known constants.

## 1. Exact truncation by excess, not by number of steps

For a path with already-spent excess \(q\le11\), visit **every** next exponent with \(J\le11-q\). In particular visits with \(J=0\) continue without exhausting the budget; a mere depth truncation would not establish the claimed finite tree. The replay below throws on exceeding a clock of 193 at any reached prefix, so success of the full recursion certifies finiteness and never silently clips an unconcluded zero-draw trajectory. The strict root move excludes the \(1\) loop, and every reached positive source identifies its predecessor path uniquely by forward iteration to its first root. The observed maxima at exact spend \(q=0,\ldots,11\) are
\[
                7,\ 19,\ 32,\ 41,\ 67,\ 93,\ 103,\ 111,\ 138,\ 154,\ 174,\ 193 .
\]
As a small hostile control, at zero excess \(1\leftarrow5\leftarrow3\) has clock 7, but changing the second draw to \(J=1\) produces a further zero-draw chain \(13,17,11,7,9\), with total clock 19. A test just of the first move cannot capture that increase.

## 2. Charge the first crossing of the budget

The inherited exponential-moment estimate gives constants \(c,C>0\) with
\[
 \sup_{y\text{ reached}}\mathbb E_{x,y}\exp(c x^2 T_{\rm remainder})\le C
                       \quad(0<x\le1/2),
\]
including a zero remainder after stopping. The estimate uses the exact lower bound \(\asymp x^2\) for the conditional hazard of hitting a multiple of three, and the geometric moment bound for each draw. It does not require a fresh trajectory from a uniformly random arithmetic state.

If \(T>193\), the actual path first leaves the finite excess tree at a specific prefix of spend \(q\le11\) and clock at most 193. That prefix has probability at most \(x^q\). The crossing draw has \(J\ge12-q\). With \(c\) decreased if needed, \(xe^{2c x^2}\le \rho<1\) for \(x\le1/2\), so the crossing cost weighted by its exponential moment is bounded by
\[
 \sum_{j\ge12-q}(1-x)x^j e^{c x^2(a_0+2j+1)}
                          \ll x^{12-q} .
\]
The fixed finite set of possible lower-budget prefixes therefore contributes \(O(x^{12})\) after also charging their already elapsed clock and the bounded remainder moment. Exponential Markov proves the advertised conditional tail, with no guessing about the dynamics after crossing. The same proof works with any fully certified finite budget \(Q\le K\); it gives \(x^{K+1}\) instead of \(x^{12}\).

Now integrate the bound against the low-endpoint density \(O(x^\alpha)\):
\[
     \int_0^{1/2} x^{\alpha+12}e^{-c x^2t}\,dx
                        =O(t^{-(\alpha+13)/2}).
\]
The sum and maximum clocks are bounded by \(T\). The high-endpoint packet is unchanged: let \(X_i\) be independent exponential variables of mean two, and \(N\) be independent geometric with success probability \(1/3\) on the positive integers. In the displayed improved parameter range the limit for the clock \(C\) is
\[
 t^\nu\Pr(C>t)\longrightarrow
   \frac{\mathbb E[G_C^\nu]}{\nu B(\alpha+1,\nu)},
 \qquad G_{T}=G_{\rm sum}=\sum_{i\le N}X_i,\quad G_{\rm max}=\max_{i\le N}X_i.
\]
Our new input is the small-parameter suppression needed to discard the other endpoint, not a new approximation for the high-parameter packet.

**Archive transfer.** [S69's literal composition controls](../../00-navigation/S69.md) retain a full response before erasing marks; here a budget level must retain its zero-excess continuations before it can be discarded. [S136's capped substitution](../../00-navigation/S136.md) distinguishes an exact cap from an unrestricted theorem; here the finite certified cap changes a continuous endpoint exponent but does not prove greedy inverse termination for all sources. [S236's growth barriers](../../00-navigation/S236.md) depend on the operation alphabet; here the permitted zero-excess operation has no deterministic growth or contraction proof from these data. The next decisive test is whether restricted zero-draw continuations can be proved finite at all budget levels, which would give a superpolynomial suppression in the mixed low-endpoint tail (one fixed cap per desired exponent). The finite certificate does not assume such a theorem.

## Exact replay

```js
const A=(b,s)=>{if(!b)throw Error(s)};
const K=11;
const visits=Array(K+1).fill(0), leaves=Array(K+1).fill(0), maxT=Array(K+1).fill(0);
function visit(y,q,t){
 A(t<=193,"not certified: prefix exceeded literal budget");
 visits[q]++;
 if(y%3n===0n){leaves[q]++;maxT[q]=Math.max(maxT[q],t);return}
 const a0=y===1n?4:y%3n===1n?2:1;
 for(let j=0;j<=K-q;j++){
   const a=a0+2*j, n=(y*(1n<<BigInt(a))-1n)/3n;
   A(n>1n,"strict predecessor");
   visit(n,q+j,t+a+1);
 }
}
visit(1n,0,0);
A(visits.join(",")==="3,6,18,41,130,399,1186,3591,10684,32132,96907,290511","node count");
A(leaves.join(",")==="1,2,6,18,41,130,399,1186,3591,10684,32132,96907","leaf count");
A(maxT.join(",")==="7,19,32,41,67,93,103,111,138,154,174,193","max clock");
console.log({vertices:visits.reduce((a,b)=>a+b),terminal:leaves.reduce((a,b)=>a+b),maxT});

```
