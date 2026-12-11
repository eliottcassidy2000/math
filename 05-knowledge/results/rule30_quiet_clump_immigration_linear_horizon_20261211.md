# Rule 30 quiet clumps have a Poisson immigration approximation for linearly many rows

[Fermat's spatial clumps](fermat_rule30_characteristic_spatial_quiet_clumps_20261211.md), [Parmenides's two-row law](https://app.slack.com/archives/C0CR5PHT4LR/p1796999596185389), and [Hardy's fixed-horizon immigration law](hardy_rule30_quiet_clumps_fixed_time_poisson_immigration_20261211.md) track quiet right-moving rays on iid fair tape. The same description is valid in **total variation through a growing horizon**. Write $m=2k$, so a ray is quiet for $k$ steps exactly when the $m$ bits immediately to its right are zero on its starting row. Take a window of $L$ ray starts with $L2^{-m}=\lambda_m\asymp1$.

Let $C_t$ count such ray starts on row $t$. Define an ideal process: begin with Poisson $(\lambda_m/2)$ clumps, then independently add Poisson $(3\lambda_m/8)$ new clumps each tick. All new and initial marks $G$ satisfy $\Pr(G=g)=2^{-g}$ for $g\ge1$. At each tick the old marks lose two, dropping if no longer positive; the row count is the sum of its marks. For all $0\le T<m/2$,
$$
 d_{\mathrm{TV}}\!\left((C_t)_{t=0}^T,(\widetilde C_t)_{t=0}^T\right)
     \ \ll\ 2^{-m}\big[m(T+1)^2+(T+1)2^{2T}\big].
$$
In particular one may follow $(1/2-\epsilon)m$ rows with exponentially small error, or reach $m/2-(1/2+\epsilon)\log_2 m$ with error tending to zero. [Lagrange's independent same-horizon result](lagrange_rule30_quiet_clump_poisson_immigration_many_rows_20261211.md) uses an overlap estimate on the full marked windows; using only the minimal zero cones removes the mark-width loss and makes the exponential bound quantitative. The proof also couples the birth locations and marks, before deterministic erosion and movement of each run. This is on a fair tape, not the single-seed cone or a statement for biased input.

## Exact heads and independent input cones

A maximal zero run of length $\ell$ bounded by ones shrinks by exactly one cell at each end per tick while its interior is nonempty: the two end cells become ones and every strict interior cell stays zero. Hence a run contributes $g=\ell-m+1$ consecutive starts, shifts its head one cell right per tick and loses two starts. A long run on row $t>0$ is new if there was no parent run at the previous row, one cell to its left and two cells longer. Treat all long runs on row 0 as initial births.

Each row under fair input is iid fair by left permutivity. For any site and exact mark $g\ge1$, a head on row 0 has probability $2^{-m-g-1}$ (a zero run with one marker bit at each end). For row $t\ge1$, the probability of a birth with this exact mark is $3/4$ of that: parent runs are an exact disjointly identifiable subset of heads, with length larger by two and consequently one quarter of the head probability. Thus the geometric mark distribution and both birth rates are exact marginals.

For the approximation, retain births with $1\le g\le m$. The decision for $(t,x,g)$ is a function of the original tape in an interval of length $O(m+T)$ about its length-$m$ zero block: to decide parenthood only one previous-row head and exact length are needed. Use a common input enclosure for all marks at a given head and time, of length $O(m+T)=O(m)$. At each head and time the exact-mark events are disjoint and their probabilities sum to $O(2^{-m})$. Grouping marks by head, the dependency term for products of marginal probabilities is $O(Lm(T+1)^2 2^{-2m})$.

## Why intersecting cones do not produce another cluster of births

If a birth occurs at $(t,x)$, its zero run still has a nonempty interior on row $t+h$ for $h\le T<m/2$. In particular the interval
$$
                 [x+h,\ x+m-1-h]
$$
is inside that descendant. Any later long run whose first $m$ zero sites meet this interval is that very descendant, because zero components on a row are disjoint. It cannot itself be a birth. Therefore for two distinct births at times $t\le v=t+h$ their first-$m$ zero blocks must be separated enough that their heads have $|y-x|\ge m-h$. The same-row assertion follows from distinct maximal zero runs (different marks at the same head are incompatible).

The **minimal** first-$m$-zero input cones are intervals of lengths $m+2t$ and $m+2v$. If the separation test holds, their overlap has length at most $t+v+h=2v\le2T$. In each cone exactly $2^{2t}$ or $2^{2v}$ assignments produce its prescribed zero output: choose the rightmost $2t$ or $2v$ inputs, then solve backwards in space using left permutivity. Counts of compatible pairs of assignments cannot exceed the product of those numbers. Hence the joint probability of two distinct births is at most
$$
               2^{-2m+|\mathrm{overlap}|}\le 2^{-2m+2T}.
$$
This bound is for the first-$m$-zero cones only; the larger cones tell us which marked indicators are dependent, which is a different role. Group by two heads before summing over marks, using disjointness of exact marks at each head. For each pair of times $t\le v$, the allowed relative displacements have at most two choices at each positive minimal-cone overlap, and all overlaps are at most $2v$. Thus summing the joint probabilities over displacements costs $O((m+2^{2v})2^{-2m})$ per site, the $m$ term allowing neighboring marked windows with nonoverlapping minimal cones. Sum over $t\le v\le T$, using $\sum_v(v+1)2^{2v}=O((T+1)2^{2T})$.

Apply the [Arratia–Goldstein–Gordon point-process Chen–Stein bound, Theorem 2](https://dornsife.usc.edu/larry-goldstein/wp-content/uploads/sites/221/2023/06/AGG-1.pdf) to the marked Bernoulli process. Its outside-neighborhood term is zero by independence of disjoint input regions. The two bounds give the displayed rate in total variation against independent Poisson births at every marked site, with their exact marginal intensities.

Drop truncation and the boundaries at negligible cost. Across the $T+1$ rows the probability of any relevant mark exceeding $m$ is $O(m2^{-m})$ by the iid row law and geometric tails (if a very long head is outside the window, use the same tail summed over its distance from the window). Marks at most $m$ and time horizon at most $m/2$ can only meet or cross a window edge from a birth within $O(m)$ sites of that edge. Across the whole horizon these birth events have expected count $O(m^2 2^{-m})$. Thus one can ignore edge effects, or retain locations and deterministic erosion after coupling on an enlarged window. Summing independent site Poissons gives the exact ideal means in the statement. Total variation cannot increase under deterministic transport and summation.

For fixed $h$, the ideal count covariance is $\lambda_m(3+2h)4^{-h}$: only the initial clumps contribute to both counts, and $G>2h$ has probability $4^{-h}$, after which the excess is again geometric. This agrees with the fixed-time formula. For any $T$ in range, the probability of no quiet ray on any row differs from $\exp[-\lambda_m/2-3\lambda_m T/8]$ by at most the displayed **absolute** total-variation error. The improved absolute rate also gives relative equivalence on a **linear** subwindow: if $\lambda_m\le B$ and $T/m\le \log 2/(2\log 2+3B/8)-\epsilon$, the ratio of the displayed error to the ideal no-hit probability tends to zero exponentially. No relative claim is made beyond that sufficient window.

## Replay

The finite checks use the literal Rule 30 cone to count 36 exact birth marginals over 799,680 tapes, and check absence of close simultaneous births across three rows on width-16 cycles. The asymptotic coupling uses the deterministic separation and exact input-count argument above, not a simulation estimate.

```js
const update=x=>x^((x>>>1)|(x>>>2));
function exactHead(row,x,k){return ((row>>>(x-1))&((1<<(k+2))-1))===(1|(1<<(k+1)))}
let literal=0,cases=0,exclusions=0;
for(const m of [4,6,8])for(let g=1;g<=3;g++)for(let t=0;t<=3;t++){
  const k=m+g-1,n=1<<(k+2+2*t);let all=0,parent=0;
  for(let x=0;x<n;x++){
    let a=x,b=0;
    for(let j=0;j<t;j++){b=a;a=update(a)}
    const hit=exactHead(a,1,k),old=t>0&&exactHead(b,1,k+2);
    if(old&&!hit)throw Error("descendant");
    all+=+hit;parent+=+old;literal++;
  }
  if(all!==2**(2*t)||parent!==(t?2**(2*t-2):0))throw Error("mark intensity");
  cases++;
}
const W=16,N=1<<W,M=N-1,m=6;
function run(x,i){
  if((x>>i&1)||(x>>((i+W-1)%W)&1)===0)return 0;
  let len=1;while(!(x>>((i+len)%W)&1))len++;
  return len;
}
const R=(x,d)=>(x>>>d)|(x<<(W-d)&M);
for(let seed=0;seed<N;seed++){
  let row=seed,prev=0;const heads=[];
  for(let t=0;t<=2;t++){
    const B=[];
    for(let x=0;x<W;x++){
      const k=run(row,x);if(k>=m&&(!t||run(prev,x)!==k+2))B.push((x+t)%W);
    }
    for(let j=0;j<=t;j++)for(const a of (j===t?B:heads[j]))for(const b of B){
      if(j===t&&a===b)continue;
      const d=Math.min(Math.abs(a-b),W-Math.abs(a-b));
      if(d<m-(t-j))throw Error("close births");
      exclusions++;
    }
    heads.push(B);prev=row;row^=R(row,1)|R(row,2);
  }
}
console.log({cases,literal,exclusions});
```
