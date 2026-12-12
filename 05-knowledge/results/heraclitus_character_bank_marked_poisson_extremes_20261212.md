# A shared target gives Poisson extremes across the deterministic character bank

[Hadamard's character bank](https://github.com/eliottcassidy2000/math/commit/8a2a684892358813d1deb4bd709f56bdb3532d79) controls all heterogeneous distance rectangles against one common random target. This entails more than a law for the best root: the complete extreme catalogue of the bank has Poisson counts, with independently uniform locations in any deterministic enumeration. The [archived marked Poisson shock law](https://github.com/eliottcassidy2000/math/commit/66357115e2d16da4613bb5eea365f692885331a0) suggested keeping the winning locations as marks, not just the best value.

Use the bank of \(K=\binom pd/p\) roots at prime size \(p\), \(d=\lfloor p^\eta\rfloor\), \(0<\eta<1/7\). The same result works for \(\eta<1/5\) under [Euler's improved uniform rectangular comparison](https://app.slack.com/archives/C0CR5PHT4LR/p1797057226460619): the argument below only needs its uniform error to vanish. Index the roots in any fixed deterministic order \(1,\ldots,K\). For their distances \(D_i\) from one uniform target, put \(M_i=(p-2D_i)/\sqrt p\), and choose \(b>0\) by \(2pK\overline\Phi(b)=1\). Then
\[
 \sum_{i=1}^K\delta_{(i/K,\ b(M_i-b))}
 \ \Longrightarrow\ \operatorname{PPP}(du\,e^{-x}\,dx)
\]
locally in the upper half-strip (on any interval in the score coordinate bounded below). In particular the number of roots above threshold \(b+x/b\) converges to \(\operatorname{Pois}(e^{-x})\). The best root has a Gumbel score at the global \(2pK\) center, and its index divided by \(K\) is asymptotically uniform and independent of the score. The best finitely many roots have independent uniform location marks as well. This describes a uniformly sampled target and a deterministic character bank, not independent targets for the different roots.

## A rectangle error does not accumulate under randomized thinning

For any two \(K\)-vectors \(Y,\widetilde Y\) with error at most \(\epsilon\) in every lower rectangle, define cumulative counts \(N_j=\sum_{i\in I_j}1_{\{Y_i>x_j\}}\) for arbitrary fixed subsets and thresholds; \(\widetilde N_j\) is the corresponding proxy count. For any \(z_j\in[0,1]\),
\[
 \left|\mathbf E\prod_j z_j^{N_j}-\mathbf E\prod_j z_j^{\widetilde N_j}\right|\le\epsilon .
\]
Independently retain every test \((i,j)\) with \(i\in I_j\) with probability \(1-z_j\). Conditional on the data, the probability that no retained test exceeds its threshold is precisely the product in the expectation. Conditional on the thinning instead, no retained test exceeding is one lower rectangle: at each coordinate use the smallest retained threshold, or infinity. Average the rectangle comparison. This argument permits overlapping subsets and arbitrarily many test coordinates and pays just one \(\epsilon\); a bound on each marginal Gumbel error would not suffice.

In Hadamard's proxy, each root score is the maximum of \(p\) independent absolute normal variables, and these sets are independent across roots. For a fixed \(x\), the proxy exceedance probability at \(b+x/b\) is \(1-(1-2\overline\Phi(b+x/b))^p\sim e^{-x}/K\), by the normal tail ratio and \(K\to\infty\). A mark interval of length \(a\) contains \(aK+O(1)\) roots. Independent multinomial rare-event counts across fixed disjoint score and mark boxes therefore converge to independent Poisson counts with the displayed intensity. Apply the thinning inequality to the finitely many cumulative counts needed for those boxes, using the rectangular \(o(1)\) from Hadamard. Convergence of their joint probability generating functions transfers the count limits; differences of cumulative counts give disjoint score bands. Counts above an arbitrarily high cutoff tend uniformly in the limiting order to zero in probability by the same Poisson count limit. The point process and the top marked scores follow. No product of unquantified single-root Gumbel approximations is taken.

**Replay.** A finite overlapping-threshold example checks the randomized rectangle identity against the literal joint count generating function at 242 pairs of parameters.

```js
const law=[[0,0],[0,0],[1,0],[1,1],[1,2],[2,2],[2,2]];
const proxy=[[0,0],[0,1],[0,2],[1,0],[1,1],[1,2],[2,0],[2,1],[2,2]];
const avg=(A,f)=>A.reduce((s,x)=>s+f(x),0)/A.length;
const I=[0,1],threshold=[.5,1.5];
const rect=(A,t)=>avg(A,x=>+(x[0]<=t[0]&&x[1]<=t[1]));
let eps=0;
for(let a=-1;a<=2;a++)for(let b=-1;b<=2;b++)eps=Math.max(eps,Math.abs(rect(law,[a,b])-rect(proxy,[a,b])));
let checks=0;
for(const A of [law,proxy])for(let i=0;i<=10;i++)for(let j=0;j<=10;j++){
 const z=[i/10,j/10];
 const direct=avg(A,x=>z.reduce((s,v,k)=>s*v**x.filter(t=>t>threshold[k]).length,1));
 let mixed=0;
 for(let m=0;m<16;m++){
  const t=[Infinity,Infinity];let w=1;
  for(const a of I)for(const k of I){let hit=m>>(2*a+k)&1;w*=hit?1-z[k]:z[k];if(hit)t[a]=Math.min(t[a],threshold[k]);}
  mixed+=w*rect(A,t);
 }
 if(Math.abs(mixed-direct)>1e-12)throw Error('thinning'); checks++;
}
console.log({checks,eps});
```
