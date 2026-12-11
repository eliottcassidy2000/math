# Quantitative tree certificates at the sparse CRT matching transition

December 11, 2026. [Euler's matching argument](https://app.slack.com/archives/C0CR5PHT4LR/p1796964398452659) extends [the subcritical Poisson law](kaczynski_sparse_random_crt_poisson_savings_from_marked_squares_20261211.md) to \(c=e\), with a [supercritical Poisson bracket](https://app.slack.com/archives/C0CR5PHT4LR/p1796964424753499). The exact critical depth constant and intensity opening were also obtained concurrently by [Kaczynski](https://github.com/eliottcassidy2000/math/commit/128f40be0e8ecc853c834ef5a4b1367bc3e652b6). The extra result here is an explicit finite-\(n\) certification rate even inside a window around \(e\).

Let \(G\) be bipartite with \(n\) vertices on each side and edge probability \(c_n/n\). For \(|c_n-e|\le A/\log n\), with probability \(1-O_A((\log n)^{-1/2})\), **every square's contribution to the CRT saving is decided by disjoint tree neighborhoods of depth \(\lfloor a\log n\rfloor\)**, for any sufficiently small fixed \(a>0\). For fixed \(0<c<e\) this failure bound is \(O_c(n^{-\eta_c})\) for some \(\eta_c>0\). This is a quantitative certification statement, not a total-variation error estimate for Poisson convergence. The matching threshold \(e\) also occurs in [Aronson–Frieze–Pittel's analysis of Karp–Sipser](https://onlinelibrary.wiley.com/doi/10.1002/%28SICI%291098-2418%28199803%2912%3A2%3C111%3A%3AAID-RSA1%3E3.0.CO%3B2-%23); the marked observable here is the gain lost by limiting internal square edges to one.

## Boundary messages via exact matching deficits

Remove all edges of the marked squares, and suppose their outward radius-\(R\) trees are disjoint. Fix any matching of external edges, including the edges that consume some depth-\(R\) vertices. In each remaining root tree the root's *available* bit is one if deleting the root does not lower its matching optimum. It is one exactly when every child bit is zero, treating an externally consumed child as unavailable. Indeed without the root the child optima add, and matching the root to an available child is exactly the possibility of increasing their sum by one. Thus unknown boundary bits are bracketed by applying this antitone recurrence to both all-zero and all-one boundaries, reversing the bounds at each step.

Keeping the external matching fixed, each internal square edge has net gain \(1\) minus the number of its blocked endpoints, relative to the independent root optima. A positive gain arises only from edges between two available roots. A square loses one unit from the one-edge bottleneck if and only if all four roots are available: then two disjoint positive edges are possible, otherwise at most one. Contributions of disjoint trees add for fixed exterior. Maximizing over the exterior preserves the lower and upper bounds: the saving lies between the number of squares whose roots are all certified available, and the number with no certified blocked root. This proof explains why certification of a square does not require its host component to be small.

## Exact gap at the critical recursion

Put \(f_c(x)=e^{-cx}\) and let \(\alpha_R,\beta_R\) be the increasing lower and decreasing upper probabilities that the root is available, from the two extreme boundaries. Their recursion is
\(\alpha_{R+1}=f_c(\beta_R),\ \beta_{R+1}=f_c(\alpha_R)\), starting at \(0,1\). At \(c=e\) both limits are \(1/e\). In coordinates \(x=e(p-1/e)\), one step is \(\phi(x)=e^{-x}-1\). The two-step Taylor expansion is
\[
 \phi(\phi(x))=x-\frac{x^3}{6}+\frac{x^4}{24}+O(x^5).
\]
Along either extremal iterate, \(x\ne0\) at every finite step, and each two steps increase \(x^{-2}\) by \(1/3+o(1)\). Hence
\[
 \beta_R-\alpha_R \sim \frac{2\sqrt6}{e\sqrt R}.
\]
In particular the critical obstruction is polynomial in depth, rather than the exponential contraction at a fixed \(c<e\) where the two-step derivative at the fixed point is \((cu)^2<1\), \(u=e^{-cu}\).

For uniformity when \(|c-e|=O(1/R)\), center instead at the unique \(u(c)\) and use \(x=c(p-u(c))\). The centered one-step map is \(cu(c)(e^{-x}-1)\). Its second iterate \(F\) satisfies, for a uniform sufficiently small \(|x|\),
\[
 |F(x)|\le(1+C/R)|x|-b|x|^3,\qquad b>0.
\]
This follows by Taylor expansion: the linear coefficient changes by \(O(1/R)\), the quadratic coefficient is \(O(1/R)\), and the cubic coefficient tends to \(-1/6\). A fixed initial number of steps puts both iterates in this small neighborhood uniformly as \(c\to e\), by continuity. For \(j\le R\), rescaling \(|x_j|\) by \((1+C/R)^{-j}\) gives a sequence decreasing by at least a constant times its cube (and remains in the Taylor neighborhood by choosing the entry neighborhood smaller by a constant factor). Its inverse square consequently grows linearly. Thus the ambiguity probability at depth \(R\) is \(O_A(R^{-1/2})\) in the stated window.

On the supercritical side let \(x=c\alpha_\infty,y=c\beta_\infty\), with \(\alpha_\infty<\beta_\infty\), and write \(s=(\log(y/x))/2\). Euler's two-cycle equation yields \(y-x=2s\) and \(\log c=s\coth s+\log(s/\sinh s)=1+s^2/6+O(s^4)\). The two Poisson intensities in the bracket differ by \((y^4-x^4)/4\sim2s\sim 2\sqrt{6(c-e)/e}\). This quantifies unresolved mass as \(c\downarrow e\) from above; it does not determine the saving law at any fixed \(c>e\).

## Transfer at growing depth

Take \(R=\lfloor a\log n\rfloor\), small enough that the expected size of four (or eight) independent Poisson exploration trees is \(O(n^{1/16})\) uniformly for \(c\) near \(e\). Condition on one specified square, or two disjoint specified squares, being present. Expose their neighborhoods simultaneously, omitting the known square edges; stop if the total size reaches \(n^{1/4}\). The probability of reaching the cap is \(O(n^{-3/16})\) in the comparison Poisson forest by Markov. Below the cap, each binomial neighbor draw couples to its Poisson draw with error \(O(n^{-3/4})\), from the lost explored vertices and the binomial-to-Poisson error. Summing over explores and possible collision edges costs \(O(n^{-1/2})\). So the local messages and the simultaneous tree/disjointness condition differ from the independent branching model by \(O(n^{-3/16})\) in these marked tests.

The expected numbers of present squares and ordered pairs of disjoint squares are bounded. Squares sharing vertices and nonstar bicliques larger than squares occur with probability \(O(n^{-1})\), by counting the finite excess-bearing unions and \(K_{2,3}\). Sum the coupling error and the four-root ambiguity bound over the marked tests. This proves that every square is resolved with the stated probability, and Euler's integral-flow identity turns its resolved marks into the exact CRT saving. For fixed \(c<e\), choose \(a\) small depending on \(c\); the same exploration works with a polynomially small coupling error and the message gap contracts exponentially in \(R\).

## Exact finite replay

The code checks the deterministic sandwich with 800 square neighborhoods and varying exterior connections, using direct bipartite matching with and without the one-edge constraint. In 483 cases the extreme bounds agree.

```js
let seed=43217;
function pick(n){seed=(1664525*seed+1013904223)>>>0;return seed%n;}
let tested=0,certified=0;
for(let a=0;a<800;a++){
  let side=[0,1,0,1],kids=[[],[],[],[]],edges=[],tip=[];
  function add(s){side.push(s);kids.push([]);return side.length-1;}
  for(let r=0;r<4;r++){
    const typ=pick(5);
    if(!typ)continue;
    const v=add(1-side[r]);kids[r].push(v);edges.push([r,v,false]);
    for(let t=0;t<typ-1;t++){const w=add(side[r]);kids[v].push(w);edges.push([v,w,false]);tip.push(w);}
  }
  let outside=[add(0),add(1)];
  for(const u of tip)for(const v of outside)if(side[u]!==side[v]&&(pick(7)<4))edges.push([u,v,false]);
  if(pick(2))edges.push([...outside,false]);
  for(let i=0;i<4;i++)edges.push([i,(i+1)%4,true]);
  const B=new Set(tip);
  function range(v){
    if(B.has(v))return [0,1];
    const C=kids[v].map(range);
    return [Number(C.every(x=>x[1]===0)),Number(C.every(x=>x[0]===0))];
  }
  const flags=[0,1,2,3].map(range);
  const lo=Number(flags.every(x=>x[0])), hi=Number(flags.every(x=>x[1]));
  const left=side.flatMap((s,i)=>s?[]:[i]), adj=Array.from({length:side.length},()=>[]);
  edges.forEach(([u,v,s])=>{if(side[u]) [u,v]=[v,u];adj[u].push([v,s]);});
  function opt(cap){
    const memo=new Map();
    function f(i,S,k){
      if(i===left.length)return 0;
      const key=[i,S,k].join();if(memo.has(key))return memo.get(key);
      let m=f(i+1,S,k);
      for(const [v,q] of adj[left[i]])if(!(S>>v&1)&&(!q||k<cap))m=Math.max(m,1+f(i+1,S|1<<v,k+Number(q)));
      memo.set(key,m);return m;
    }
    return f(0,0,0);
  }
  const d=opt(2)-opt(1);if(d<lo||d>hi)throw [edges,flags,d];
  tested++;if(lo===hi)certified++;
}
console.log({tested,certified});
```
