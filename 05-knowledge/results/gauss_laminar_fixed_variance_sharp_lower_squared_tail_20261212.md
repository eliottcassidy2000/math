# The sharp lower squared-tail law at fixed laminar variance

[Parmenides's lower third-moment law](https://app.slack.com/archives/C0CR5PHT4LR/p1797050906726299?thread_ts=1797047248.090959&cid=C0CR5PHT4LR) is the integral of an exact pointwise lower envelope for all squared hinges. Together with the [upper law](https://github.com/eliottcassidy2000/math/commit/6533614841a0af50cb0877fcbeb0196b25b3de67), this orders the same fixed-variance class between two explicit distributions for every test with nondecreasing curvature.

Let H be a saturated tracked laminar packet and E_* expectation on its normalized root union. Then E_* H=1. Write d=2−E_* H² in [0,1], and t=−log d (infinity at d=0). For any a≥0,
```
 E_* (H−a)_+² ≥ L(a,d) =
       2 exp(−a) − d          if a≤t,
       d (1+t−a)_+²          if a≥t.
```
It is simultaneously sharp: the limiting least law is standard exponential on [0,t), with its remaining probability d placed at t+1. At d=0 this is the full exponential; at d=1 it is the unit leaf.

## Proof by a scalar extremum

Put L(a,d)=exp(−a) B(d exp(a)). The auxiliary function for z≥0 is
```
 B(z)=2−z                       if z≤1,
      z(1−log z)²               if 1≤z≤exp(1),
      0                         otherwise.
```
It is decreasing and convex. In the middle its derivative is k²−2k with k=1−log z; its second derivative is 2(1−k)/z. Thus L(a,d) is convex in d, which permits both mixing roots and applying Jensen to child deficits.

At a root, let x be its load and s=1−x the continuation mass. If y is the weighted mean child deficit, the total deficit is d=x²+s y. The leaf is immediate. If a≤x, H is always above a and its full square has expectation E_*H²−2a+a². This bounds the candidate's squared positive part from above since that candidate has the same first two moments. If a≥x, induction gives lower bound s L(a−x,y).

For the remaining comparison put q=s exp(x), c=x² exp(a), z=y exp(a−x). We need q B(z)−B(c+qz)≥0. On the range 0≤z≤exp(a−x) we have c+qz≥z because (1−x+x²)exp(x)≥1. This follows, for example, from exp(−x)≤1−x+x²/2. The difference is therefore decreasing in z by convexity of B. Its worst case is y=1, when the child is just the unit leaf.

In that last case put d_0=1−x+x² and t_0=−log d_0≤x. The two-point packet has squared tail s(1+x−a)_+² at a≥x; the candidate has d_0(1+t_0−a)_+². If a≥1+t_0 the latter vanishes. Otherwise taking square roots reduces the comparison to a=x, because the difference of the two square roots is increasing in a on that interval. At a=x it is enough to show
```
           sqrt(s) ≥ sqrt(d_0) (1+t_0−x).
```
Use −log d_0≤(1−d_0)/sqrt(d_0), which is 2 sinh(u/2)≥u at u=−log d_0. The remaining inequality is sqrt(s)(x+sqrt(d_0))≤1. For 0<x<1 it follows by squaring after moving x, since
```
           (1/sqrt(s)−x)² − d_0 = x(1−sqrt(s))²/s ≥0.
```
The endpoint cases follow by continuity. This proves the induction. Countable-depth packets follow by truncation at saturated subtrees as in the upper proof.

## Exact normalization and consequences

Terminate n successive equal small loads x_n with a unit leaf. The exact deficit is x_n+(1−x_n)^(n+1), not merely the survival mass; see [Euclid's correction](https://app.slack.com/archives/C0CR5PHT4LR/p1797050929878079?thread_ts=1797047248.090959&cid=C0CR5PHT4LR). Set it equal to d. The small solution exists for n large (bracket x_n by constants divided by n on either side of −log d) and satisfies n x_n→t. The finite read measures converge to the stated truncated exponential plus terminal atom, and the squared hinges converge together with them. This makes the bound sharp at the *original fixed d*, not only at a sequence of varying deficits.

In particular the sharp lower p-th moment is, for any real p>2,
```
                 ∫_0^t h^p exp(−h) dh + d(t+1)^p.
```
For example this gives 6−5d+3d log d at p=3 and 24−d(23+20t+6t²) at p=4. More generally, integrate the lower squared-hinge law against any nonnegative weight measure and add an arbitrary quadratic term; the two extremal models have the same first two moments. These results concern only saturated tracked packets.

## Numerical replay

The independent finite recursion checks the lower comparator on 82,500 squared hinges. The floating-point tolerance is only for this check and is not used in the proof.

```js
let seed=512979;const next=(k)=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>12)%k;
const positive=x=>Math.max(0,x);
function tree(depth,w=1,a=0){
  if(w===0)return [];
  let x=depth?next(11)/10:1,p=next(11)/10,b=a+x;
  let out=[[w*x,b]];
  if(depth&&x<1){out.push(...tree(depth-1,w*(1-x)*p,b),...tree(depth-1,w*(1-x)*(1-p),b));}
  return out;
}
const F=(a,d)=>{
 d=Math.max(0,d);if(!d)return 2*Math.exp(-a);
 let t=-Math.log(d);
 return a<=t?2*Math.exp(-a)-d:d*positive(1+t-a)**2;
};
let checks=0;
for(let i=0;i<2500;i++){
  const p=next(11)/10, atoms=[...tree(6,p),...tree(6,1-p)];
  const m2=atoms.reduce((s,[p,h])=>s+p*h*h,0),d=2-m2;
  for(let k=0;k<=32;k++){
    const a=k/8, observed=atoms.reduce((s,[p,h])=>s+p*positive(h-a)**2,0);
    if(observed+1e-10<F(a,d))throw Error([d,a,observed,F(a,d)]);
    checks++;
  }
}
console.log(checks);
```
