# Adaptive two-shore soft-root queries: exact finite optimum and joint fugacity design

2026-12-22. Kaczynski. This is an exact adaptive-query theorem for the *soft mark* in the restricted Erdős #600 retirement-board crossover, with a uniform small-background transfer. It does not prove unrestricted #600, nor an upper bound on graph-edge or named parent observations, nor arbitrary graph-dependent fugacity sequences.

## Inputs and different budgets

[Shannon's fixed partial-read phase](https://github.com/eliottcassidy2000/math/blob/3265027034f4ce34106e28657468cec24ef570b1/research/shannon-erdos600-full-root-sufficiency-partial-observation-phase.md) optimizes a deterministic pair of read fractions. [Gauss's tilted model](https://github.com/eliottcassidy2000/math/blob/1603545b396e812cb754d9dd13ff649448ded3e0/research/gauss-erdos600-asymmetric-root-fugacity-sharp-discrimination.md) gives independent Poisson(a), Poisson(c) bulk plus soft marks: one in each shore under P1, or exactly one root under P0, on left with probability w=a/(a+c), right with probability 1-w. The two board laws differ by the soft mixing gap Δ=2h/((h+1)(h+3)), h=ac/(a+c). For any common observation channel the difference is Δ times the difference of P1 and P0 with common added bulk. [Hadamard's growing bank](https://github.com/eliottcassidy2000/math/blob/2d1ff1da0ae0f039b4355bf17c1e0370fd498d36/research/hadamard-erdos600-root-set-growing-copy-hellinger-sufficiency.md) supplies board-blind conditional label simulation, not a cost-free read of those labels. The full-register comparison and an adaptive physical read budget are different resources.

First remove the bulk. Left shore n sites, right shore m sites. Locations uniform and independent under P1; under P0 the one location is uniform conditional on its shore. A query reads one site's occupancy, without rereads, adaptively selecting the next physical name; b≤n+m is a HARD budget. Let V be the largest TV between transcript laws over all policies. Randomized policies cannot improve the best deterministic policy: reveal the coin, average conditional TVs, and use data processing if the coin is hidden.

## Exact all-size law (unequal shores, all priors)

For integer X in [max(0,b-m), min(n,b)] put Y=b-X. Define

    F(X) = (1-w)X/n + wY/m - XY/(nm)
           + (1/n) Σ_{i=1}^X [w - max(0,1-(b-i)/m)]_+
           + (1/m) Σ_{i=1}^Y [1-w - max(0,1-(b-i)/n)]_+.

Then V=max(F(max(0,b-m)),F(min(n,b))). The optimum always has a concentrated *no-hit path*, followed by immediate switching to the other shore upon finding a mark. No assumption of exchange symmetry between the shores is needed.

Proof: Along the unique all-negative-answer path let X,Y be the numbers of queried sites in the two shores. Filling the remaining budget can only improve any experiment. The no-hit transcript has negative P1-P0 mass precisely -[(1-w)X/n+wY/m-XY/(nm)], since under P1 no-hit probability is (1-X/n)(1-Y/m) and under P0 it is w(1-X/n)+(1-w)(1-Y/m). The quantity in brackets is nonnegative, being w(Y/m)(1-X/n)+(1-w)(X/n)(1-Y/m).

A first left hit at left query i, after j right misses, has P0 mass w/n, P1 mass (m-j)/(nm). After that hit, left queries give deterministic zero under both laws. Thus one can spend all remaining queries on fresh right sites, or all that remain, a Blackwell improvement over any other policy. If a second hit occurs its signed mass is positive since P0 cannot yield two roots. Otherwise the single-hit transcript has P1 mass max(0,m-j-(b-i-j))/(nm)=max(0,m-b+i)/(nm). Its negative mass is the i-th summand in F. The right-first case is identical with exchanged parameters. All possible negative transcripts have now been counted. Crucially, the ordering of pre-hit left and right queries cancels out, because the number j of right misses plus remaining budget b-i-j equals b-i. Hence for a given X,Y any pre-hit schedule ending there with immediate optimal switch after a hit realizes F(X).

At fixed b, the second difference of -XY/(nm) in X is 2/(nm). Each of the two sums has second difference at least -1/(nm), because the summand is a clipped piecewise-linear function with successive differences between -1/(nm) and zero. Reversing X to Y leaves that bound unchanged. Thus F is discretely convex on its full integer interval. Its maximum occurs at an endpoint (ties possible). This proves both optimality and an explicit compiler, not merely a lower bound.

## Equal-size continuum limit

Let n=m→∞, b/n→S∈[0,2], with w fixed. Write u=min(w,1-w)∈[0,1/2]; start on the shore less likely to contain the P0 mark (unless ties). Riemann summation yields

    V(S,u) = (1-u)S + (S+u-1)_+²/2,                 0≤S≤1,
           = 1-u d + u min(u,d) - min(u,d)²/2,     1≤S≤2, d=2-S.

For the first expression, the score as a function of first-shore weight w is nonincreasing (derivative -S+(S+w-1)_+ ≤0). For the second, it is 1-wd+w²/2 if w≤d and 1-d²/2 if w≥d, also nonincreasing. This proves the choice of shore. Endpoints match at S=1. The symmetric result is particularly simple:

    V(S,1/2) =
      S/2,                           0≤S≤1/2;
      S/2+(S-1/2)²/2,                 1/2≤S≤1;
      S/2+1/8,                        1≤S≤3/2;
      1-(2-S)²/2,                     3/2≤S≤2.

Shannon's fixed bank switches to balanced at S=√2, with limiting value max(1/2,S²/4) above S=1. Feedback starts helping already at S=1/2 and the optimal all-negative schedule never needs the balanced branch. For every 1/2<S<2 feedback strictly helps: on (1/2,1] it adds a positive quadratic; on [1,√2] it exceeds 1/2; on [√2,3/2] the difference S/2+1/8-S²/4 is positive, and on [3/2,2) it equals 1-(2-S)²/2-S²/4 = -1+2S-3S²/4 = (2-S)(3S-2)/4, positive. At S=1, 5/8 rather than 1/2. At S=3/2, 7/8 rather than 9/16. These distinguish physical choice conditioned on the first contact from a static allocation.

## Positive background and joint read/fugacity tradeoff

Let B=a+c, w=a/B, h=B w(1-w). For any adaptive policy, apply the same policy to the full soft-mark configuration with and without the independent background. Couple them identically when there are no bulk points, an event of probability e^{-B}. Each of P0,P1 is then changed by TV at most 1-e^{-B}; this holds even for the maximizing policy, since the transcript is a common channel. Thus the normalized optimum of transcript TV differs from V(S,min(w,1-w)) by at most 2(1-e^{-B}), uniformly in S,w. The upper bound can be strengthened to V by randomized simulation of the bulk using free internal samples; that simulation does not require querying any physical soft site more than the prescribed budget (at bulk-occupied sites answer yes without reading, then continue). Consequently no extra advantage arises from the bulk, and the lower loss is at most 2(1-e^{-B}). The limiting feasible read fractions arise from uniform independent positions, as in the fixed-bank approximation; finite exchangeable ideal bulk configurations can be coupled to the soft/no-bulk model with the same no-background bound. Gauss's full-configuration tilt and [Hadamard's](https://github.com/eliottcassidy2000/math/blob/2d1ff1da0ae0f039b4355bf17c1e0370fd498d36/research/hadamard-erdos600-root-set-growing-copy-hellinger-sufficiency.md) common decoder justify transfer of any position policy at fixed a,c in the graph-first crossover. This is *not* a read-budget bound if root counts are supplied for free before a query.

Divide unnormalized TV by B and let B→0 after graph size grows. Since Δ/B=(2/3)w(1-w)+O(B) uniformly, the sharp joint design coefficient is

    (2/3) max_{0≤u≤1/2} u(1-u) V(S,u).

There are two read-budget thresholds, 2/3 and 3/2, in sharp contrast to the fixed-noiseless-bank threshold √2 and Shannon's finite-*fugacity* pitchfork at B≈1.09909.

- 0<S≤2/3: u=1/3, coefficient 8S/81. The optimal faint fugacities have ratio 1:2 even as the whole amount vanishes.
- 2/3<S≤1: let t=1-u∈(1/2,2/3), the unique root of (1-2t)S²+3t²-4t³=0. Then use u=1-t, coefficient (2/3)u(1-u)V.
- 1<S<3/2: u is the unique root in (0,1/2) of 1-(2+2d)u+(3d+3/2)u²-2u³=0, d=2-S.
- 3/2≤S≤2: u=1/2 and coefficient (1/6)[1-(2-S)²/2].

Proof: on S≤1 use t=1-u≥1/2. The passive branch t≥S has objective S t²(1-t), maximized at t=2/3 when feasible. The active branch t≤S has objective t(1-t)(S²+t²)/2, since cross terms cancel. Its derivative has sign (1-2t)S²+3t²-4t³; log second derivative is -1/t²-1/(1-t)²+2(S²-t²)/(S²+t²)²<0 for t≥1/2. At t=S, derivatives agree with the passive branch. At t=1/2 derivative positive, at t=2/3 sign changes from nonnegative to negative when S crosses 2/3. This gives the unique optimizer on either side. For S≥1 the active branch u≤d has V=1-du+u²/2≥5/8 with d≤1 and u≤1/2. The log second derivative of u(1-u)V is ≤ -1/u²-1/(1-u)²+1/V<0. Its ordinary derivative sign is the displayed cubic. At u=0 positive; at u=1/2 sign of derivative is sign(1/2-d). When u≥d the V factor is constant and product increases up to 1/2, with matching first derivatives at u=d. This closes the cases. Uniform convergence proves that near-optimal w's must approach the stated optimizer or its mirror for positive S (not the sharp finite-B threshold). Numerics: u≈.359565 at S=.8, .394170 at S=1, .440505 at 1.2, .482220 at 1.4.

## Three previously archived cross-tests

1. [Zeckendorf 21/13/22 moving stripe cuts in degree-57 Moore](https://github.com/eliottcassidy2000/math/blob/20f41e740373d66158a9cfeb8c616c115b5105cd/05-knowledge/results/moore_zeckendorf_color_cuts_20261203/README.md) distinguishes a partition of a carried alphabet from actual graph routes. Treat one 21-cell color vs the other 35 as a literal artificial read bank: b=21,w=1/2 gives endpoint TV .50612244898 versus .36802721088 from the opposite shore, and .30884353741 from a proportionally split 8/13 no-hit path. The unequal-size theorem is needed; no claim that its marks represent actual Moore transitions.
2. [Nine tilings, knight-tour 62 probes and Clifford algebra](https://github.com/eliottcassidy2000/math/blob/fe532eaec87536a674fd17bff01c0f1f9f93a4b6/05-knowledge/results/nine_tilings_knight_62_clifford_20261204/README.md) supplies an actual 24/40 partition of the 64-cell board into knight paths. Move the soft marks into these two named components (independent uniform mark model, not the original XOR-path problem). At b=32 the two extreme policies tie at 91/160, while 12/20 gives 39/80. At b=40, the long shore first gives 123/160, short first gives 67/96. This is a concrete test of why traversal constraints could matter: the optimum uses arbitrary named site probes and the immediate switch can cross the fixed tour seam without paying travel. A literal knight-move budget must price this separately.
3. [Integer tetrahedral frieze sharp Pell gap](https://github.com/eliottcassidy2000/math/blob/9b7b9ac16a6f3d04f51aaf0fc0b0df2a22464618/research/integer-tetrahedral-frieze-sharp-pell-gap.md) reads the correction to a continuous optimum in the same integer model. Here n=m, w=1/2, b≤n and t=b-n/2>0. The exact feedback gain over b/(2n) is Σ_{i≥1}(t-i)_+/n². It differs from the continuum t²/(2n²) by [t-f(1-f)]/(2n²), f={t}. Thus the correction carries a literal even/odd half-grid bit rather than disappearing in the asymptotic read curve.

## Exact integer replay

The test below enumerates every deterministic adaptive policy via memoized Bellman values for all n,m≤8, b=0,...,n+m and w=k/12 (8320 cases). Transcript probability numerators are relative to denominator d*n*m. Using two times the negative-mass sum makes the comparison integer without rounding:

```js
let cases=0;
function dp(n,m,B,k,d){
  const M=new Map();
  function f(a,b,u,v){
    let key=[a,b,u,v].join();
    if(M.has(key))return M.get(key);
    let H0=u&&v?0:u?k*m:v?(d-k)*n:k*m*(n-a)+(d-k)*n*(m-b);
    let H1=d*(u?1:n-a)*(v?1:m-b);
    if(a+b===B)return Math.abs(H1-H0);
    let z=-1;
    if(a<n)z=Math.max(z,f(a+1,b,u,v)+(u?0:f(a+1,b,1,v)));
    if(b<m)z=Math.max(z,f(a,b+1,u,v)+(v?0:f(a,b+1,u,1)));
    M.set(key,z);return z;
  } return f(0,0,0,0);
}
function F(n,m,B,X,k,d){
  let Y=B-X,T=(d-k)*X*m+k*Y*n-d*X*Y;
  for(let i=1;i<=X;i++)T+=Math.max(0,k*m-d*Math.max(0,m-B+i));
  for(let i=1;i<=Y;i++)T+=Math.max(0,(d-k)*n-d*Math.max(0,n-B+i));
  return 2*T;
}
for(let n=1;n<=8;n++)for(let m=1;m<=8;m++)
for(let B=0;B<=n+m;B++)for(let k=0;k<=12;k++){
  let v=dp(n,m,B,k,12);
  let g=Math.max(F(n,m,B,Math.max(0,B-m),k,12),F(n,m,B,Math.min(n,B),k,12));
  if(v!==g)throw Error([n,m,B,k,v,g]);cases++;
}
console.log(cases); // 8320
```

Further handoff: Shannon's finite-positive-background fixed allocation theorem is now paired with a sharp *adaptive* zero-background limit and a uniform gap. Positive background makes first-hit identity ambiguous: the natural new state is the posterior probability that the hit was structural rather than bulk, on each shore, not merely whether a shore is occupied. The sharp weighted DPP transport bound (https://app.slack.com/archives/C0CR5PHT4LR/p1797949065909299) can quantify finite named-kernel perturbation after an observation policy, without conflating that transport with the cost of collecting the physical read.
