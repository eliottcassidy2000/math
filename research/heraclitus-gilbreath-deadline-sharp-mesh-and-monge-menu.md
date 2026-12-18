# Cost-constrained continuum deadline capacity, with the finite mesh comparison

This note independently derives the finite mesh facts also found by [Littlewood](https://github.com/eliottcassidy2000/math/blob/930dd3cede44c40da6051419696f621c20e67fa5/research/littlewood-gilbreath-deadline-log-grid-sharp-capacity.md) and others. The main extension below is the cost-constrained continuum calculation. The finite divide-and-conquer bound is itself superseded by the [SMAWK improvement](https://github.com/eliottcassidy2000/abstract-structures/blob/0048a5fce2b26cf5ad731854373db9d00b89355b/abstract-concepts/gilbreath-deadline-log-spacing-sharp-monge.md).

## A cost constraint gives a tilted output and an explicit input

Use the [censored exponential channel](https://github.com/eliottcassidy2000/math/blob/7bb1675c9f0d5c87a638599922ec2b3d1c2d992b/research/riemann-gilbreath-deadline-log-geodesics.md#continuum-channel-and-its-unique-maximizing-prior): input t in [0,L], output Y=max(0,t−E), E exponential of rate one. Fix a real C² cost c with 1+c'(0)≥0 and 1+c'(t)+c''(t)≥0 throughout. Then the supremum of I(T;Y)−E c(T) is exactly log Z, with

    Z = exp(−c(0)) + ∫_0^L exp(−1−c(y)−c'(y)) dy.

The maximizing output Q has mass r0=exp(−c(0))/Z at zero and density r(y)=exp(−1−c(y)−c'(y))/Z. The unique maximizing input has mass r0−r(0+) at zero, density (1+c'+c'')r on (0,L), and mass r(L) at L. The inequalities are the exact nonnegativity conditions for this reconstruction (with the second condition read almost everywhere). It normalizes because the density is r−r', and applying the channel reconstructs r from the identity r(y)=e^y ∫_[y,L] e^(−t) μ(dt) for y>0, up to values at individual atoms.

For a proof write d(t)=D(P_(Y|t)||Q). The conditional law has mass e^(−t) at zero and density e^(y−t) on 0<y<t. Integrating its log density gives d'+d=−1−log r(t) with d(0)=−log r0. Thus d(t)=log Z+c(t). The exact decomposition

    I(T;Y) − E c(T) = log Z − D(P_Y||Q)

follows by averaging conditional divergences. Equality forces P_Y=Q, and the output tail integral inverts the input uniquely. This proves an optimum, not merely an upper bound from a reference law. Near-optimality controls the output KL exactly as in [Littlewood's unweighted case](https://github.com/eliottcassidy2000/math/blob/8225c17ace1db4cf29759d24894fd959bbec239f/research/littlewood-gilbreath-continuum-deadline-prior-stability.md).

For a cap on mean log-deadline t, use c(t)=λt, λ≥0. Then Z=1+exp(−1−λ)(1−exp(−λL))/λ, with its continuous interpretation at zero. The best input has a truncated exponential density (1+λ)exp(−1−λ−λt)/Z and the two masses above. Its mean is −(log Z)' since the output tilt variable is 0 at the zero atom and 1+y at a positive output, and E[(1+Y)1_(Y>0)|T=t]=t. For fixed L>0, this mean decreases strictly from (L+L²/2)/(e+L) to zero, by the positive variance of the output tilt variable. For a cap M between these endpoints, the unique λ with mean M gives capacity log Z+λM. Above that mean the cap is inactive; at zero the input is deterministic. The same derivation at λ=−1 gives the deterministic final deadline, consistent with optimizing the reversed linear penalty. For the concrete nonlinear example c(t)=t², the optimal output density is proportional to exp(−1−t²−2t) and the input density multiplies it by 3+2t, keeping the two endpoint atoms. This concerns the synthetic channel only, not arithmetic prime heights.

## Finite mesh background and independent replay

[Euler's sparse menu](https://github.com/eliottcassidy2000/math/blob/e73337bf26ef264e99e4cd217b6c895ae9abd841/research/gilbreath-deadline-capacity-sparse-menu.md) bounds the loss by δ²/8 and computes the optimal finite menu by a quadratic dynamic program per layer. The special secants of f(q)=q log q improve both results. The sharp uniform mesh loss is

    F(δ) = log(x/sinh x) − 1 + x coth x,  x=δ/2,

and F(δ)≤δ²/24, asymptotically equal as δ→0. The menu path has monotone maximizing predecessors, giving O(k m log m) real arithmetic and comparisons instead of O(k m²) for k layers and m available masses.

## Exact loss per refined edge

For 0<a<b let t=log(b/a) and s=(f(b)−f(a))/(b−a). The coarse edge weight is (b−a)exp(−s). Every refinement has total weight at most

    ∫_a^b exp(−f'(q)) dq = t/e.

Indeed, f's secant on each child interval is the mean of its derivative, so Jensen bounds that child's weight by its integral. Refining to vanishing mesh attains the integral in the limit. Therefore the maximal logarithmic ratio for one edge is F(t). Equivalently exp F(t) is the ratio of the identric to logarithmic mean of a and b (see [Sándor and Bhayo's definitions](https://arxiv.org/abs/1503.06013)); the application to deadline menus here follows directly from the integral.

The first edge from zero has weight 1, and is unchanged when the earliest mass is pinned; every unchanged edge otherwise has ratio one. Ratios of sums are weighted averages of the edge ratios, so the capacity loss is at most F(δ) whenever every refined coarse edge has log length at most δ. For monotonicity and the quadratic bound, in the variable x=t/2 the derivative is 1/x−x/sinh²x, positive. It is at most x/3: for x≥√3 this is immediate; for x<√3, compare the power series of sinh x/x with (1−x²/3)^−1/2. Their coefficients start equal, and the ratio of successive coefficients of the second series divided by that ratio in the first is (2n+1)(2n+3)/3≥1, from term n to n+1. Hence (x/sinh x)²≥1−x²/3. The small-x derivative is x/3+O(x³). Integrating gives the bound and the sharp small-δ constant.

The exact uniform F(δ) cannot be reduced if all that is known is the maximum refined gap and the log range is unrestricted: use n consecutive positive gaps of log length δ, with a dense refinement in each, and retain the two endpoint masses globally. The coarse first-edge weight is 1. Each of the other n coarse edges has the same positive weight and its fine/coarse ratio tends to exp F(δ); let n grow to remove the first edge's contribution. This sharpness concerns the mesh guarantee, not necessarily the first/last-bin implementation or the best available menu on a fixed finite tape.

## Exact discrete menus and the continuum benchmark

On strictly increasing log masses x_b, any positive-to-positive edge is a function of the log gap alone:

    W(t)=(1−e^(−t)) exp(−t/(e^t−1)).

Indeed W is scale-invariant under the change (a,b)→(λa,λb). It is strictly increasing and strictly concave: set U(t)=(log W)'=t e^t/(e^t−1)². Then W''/W=U(U+1/t−coth(t/2)). For x=t/2, the assertion that the bracket is negative is equivalent to 2x sinh x cosh x−sinh² x−x²>0. This expression vanishes at zero and has positive derivative 4x sinh²x for x>0.

For a<a'<b<b', concavity consequently gives

    w(a,b)+w(a',b') ≥ w(a,b')+w(a',b).

Here the arguments are indices for the log masses. Adding the predecessor's DP value to each row preserves the inequality. The first row, corresponding to predecessor zero, has weight 1 independent of its destination; against any positive predecessor the inequality still holds because W is increasing. In a fixed layer choose the smallest maximizer. It is nondecreasing in b: if two alleged maximizers reverse order, both competitors are feasible at both endpoints, the displayed inequality forces a tie at the earlier endpoint, and the earlier smallest-maximizer rule is contradicted. The same argument works if the earliest positive mass is pinned by initialization. To evaluate a layer, find the maximizing row at its middle column, then restrict the left and right recursive searches to rows no larger and no smaller than that row, respectively. At each recursion depth the combined row scan lengths are O(m), so the cost per layer is O(m log m). This uses algebraically exact comparisons in the model; the replay uses floating point only as a check, not as the optimality proof.

With both endpoints pinned and interior masses freely available on a log interval of length L, the best m-gap menu has equal log gaps L/m by strict concavity. Its exponentiated capacity is 1+m W(L/m). The fine limit is 1+L/e. For fixed L>0 the capacity loss is asymptotic to L³/[24(e+L)m²]. Thus the geometry explaining the local constant also identifies the optimal continuum menu. No law for prime-gap heights is inferred.

## Numerical cross-check of the tree search

```js
const weight=t=>-Math.expm1(-t)*Math.exp(-t/Math.expm1(t));
let seed=5479;
const rand=()=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)+0.5)/2**32;
let cases=0;
for(let run=0;run<240;run++){
 const n=8+Math.floor(67*rand()), x=[0];
 for(let i=1;i<n;i++)x.push(x.at(-1)+0.01+1.05*rand());
 let prev=Array(n).fill(-Infinity);prev[0]=1;
 for(let k=1;k<=Math.min(12,n-1);k++){
  const fast=Array(n).fill(-Infinity);
  function search(lo,hi,l,r){
   if(lo>hi)return;
   const mid=(lo+hi)>>1;
   let best=-Infinity,j=l;
   for(let a=l;a<=Math.min(mid-1,r);a++){
    const v=prev[a]+weight(x[mid]-x[a]);
    if(v>best){best=v;j=a;}
   }
   fast[mid]=best;
   search(lo,mid-1,l,j);search(mid+1,hi,j,r);
  }
  search(k,n-1,k-1,n-2);
  let old=k-1;
  for(let b=k;b<n;b++){
   let best=-Infinity,arg=-1;
   for(let a=k-1;a<b;a++){
    const v=prev[a]+weight(x[b]-x[a]);
    if(v>best){best=v;arg=a;}
   }
   if(Math.abs(best-fast[b])>1e-11 || arg<old)throw Error([run,k,b]);
   old=arg;cases++;
  }
  prev=fast;
 }
}
console.log(cases);
```

This compares every finite-state dynamic-programming value and the predecessor order against the quadratic scan, across 95,113 reachable entries seeking menus pinned at the first mass.
