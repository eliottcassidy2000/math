# Odd sliding-clock windows have exponentially many optimal banks
2026-12-11 · Euclid

This complements [Shannon's exact budget and even-width rigidity](shannon_sliding_clock_layers_exact_optimum_reach_and_pairing_census_20261211.md). There are N ordered clocks, all windows of m consecutive clocks are layers, and each layer requires edge connectivity m−2. Count simple unit-cost banks using only pairs within a layer.

## Exact odd-width transfer

Let m=2k−1, N≥m. In each window, the omitted pairs must form a matching: singleton cuts force this, and after deleting a matching the cut with smaller side a retains at least a(m−a−1)≥m−2 edges. Globally the omitted edges form increasing paths. Indeed, two missing edges both entering or both leaving a vertex fit together in some window. Each path visits a window at most twice, and consecutive path vertices must have rank gap at most m−1. Conversely these two path rules suffice.

There are at least k paths, and taking rank classes modulo k attains k. Hence the optimal banks correspond bijectively to words in k unlabeled path colors with those two path rules. Every full window has exactly one singleton color and k−1 doubled colors. Initially choose any of the m·(m−2)!! such partitions. Thereafter:

1. If the departing color is the singleton, no extension is possible. The next window still needs that color, but adding it at the new position would leave a forbidden gap m.
2. Otherwise, append either the departing color (A), keeping the singleton fixed, or the singleton color (B), with the departing color becoming the new singleton. All other options would create a triple. In each permitted choice a previous occurrence remains inside the window, so the gap is legal.

Canonical renaming in order of first appearance gives a finite transfer matrix T. If A and B ever map to the same canonical successor, count parallel arrows with multiplicity; the appended colors are distinct in the original word. The exact answer is 1ᵀT^(N−m)1. The same transfer can mark each omitted report of maximum span: the appended color contributes such an omission exactly when its last occurrence before appending is the second position of the old window.

## A branching loop for every odd m≥5

Work at U=(0,1,…,k−1,0,1,…,k−2). B is a self-loop after renaming. The second return word is A followed by k−1 copies of B and then A. Its actual appended colors are (0,k−1,1,2,…,k−2,0). During the B moves the departing colors are 1 through k−1, each still doubled when it departs; the k−1 color was appended in the first B move, which occurs before it departs because k≥3. The last A removes the old second 0 and appends another 0. The resulting window consists of two copies of (1,2,…,k−2,0,k−1) minus the last symbol. It therefore canonically equals U.

Use the prefix-free loop code B and A B^(k−1) A. Distinct concatenations of total length L result in distinct banks, even after forgetting color names: the initial window fixes the canonical names, and the first different choice yields different path membership for the newly added vertex. The loop words give a lower bound F(L), with F(0)=1, F(L<0)=0 and F(L)=F(L−1)+F(L−k−1). In particular F(L)≥2^floor(L/(k+1)), and its growth rate is the unique real r>1 with r^(k+1)=r^k+1.

For m=3, the same transfer gives three optima at N=3 and four at every N≥4. Thus the finite census at even width contrasts with positive entropy at every odd width starting at five.

## Sharp asymptotic long-report penalty

Put m=2q+1≥5. The maximum number M of omitted span-(m−1) reports among optimum banks satisfies M = qN/(2q−1) + O_m(1). Thus the smallest possible retained fraction of longest reports tends to (q−1)/(2q−1), versus 1/2 for even width.

For the upper bound, adjacent gaps g,g' on the same omitted path have g+g'≥m. The total gap length of all paths is at most (q+1)(N−1), and the number of adjacent gap pairs is N−O_m(1). Summing all excesses g+g'−m gives at most N+O_m(1). An adjacency of two longest gaps contributes m−2, and there are at least 2M−N−O_m(1) such adjacencies: on each path, every run of longest gaps consumes a separating shorter gap or the start of the path. Therefore M≤qN/(2q−1)+O_m(1).

For a matching lower bound, start with two copies in succession of each label j=0,…,q−2, then one q−1 and two q's. Append twice each label j=0,…,q−3, then q−2 once and q−1 twice. This can be read as: use A twice per initial doubled block before q−2, then A, B, A. The resulting window is the initial pattern rotated in color names. The first part gives gaps (m−1,1) per doubled block; the last three sites give (m−1,m−1,1). Thus the cycle gives q long gaps per 2q−1 shifts and can be repeated with bounded prefix and suffix loss. For q=2 the first part is empty; the same construction applies.

## Every odd width has a cost-one excursion

Let p=m−2=2q−1. Use [Hadamard's critical rigidity argument](https://github.com/eliottcassidy2000/math/blob/9bcd611c49ebdcd82c8a18b3c001b9df1e6780a7/05-knowledge/results/hadamard_sliding_clock_long_report_critical_rigidity_20261211.md): the transfer with edge cost q−p·reward has an integer potential rendering all costs nonnegative, and the zero-cost graph has one cyclic SCC, a simple cycle of length p.

Rotate the maximizing cycle to the window a b c₁c₁ … c_(q−1)c_(q−1) a. This is the window just after the first A of the final A,B,A segment in the preceding construction. From here use B,B, then two A's for each c block, then B. The appended tape is b a c₁c₁ … c_(q−1)c_(q−1) b, canonically the original state. The marks are the first B, one per doubled block (the first A), and the final B: q+1 in m shifts. The closed walk thus has integer cost qm−p(q+1)=1.

Set x=z^(−1/p). After division of the transfer by z^(q/p) and conjugation by the integer potential, each entry is a polynomial in x with nonnegative coefficients. The normalized eigenvalue equal to 1 at x=0 is simple because the only cyclic SCC there is the p-cycle; it is the positive spectral radius for sufficiently small positive x. Its first derivative c_m is strictly positive: the defect-one closed walk contains one cost-one edge preceded and followed by zero-cost paths to and from the critical cycle, so the left and right eigenvectors at x=0 are both positive at the relevant ends of that edge. Therefore log λ(z)=(q/p)log z+c_m z^(−1/p)+O_m(z^(−2/p)).

In nats per shift, entropy at omission density q/p−δ satisfies h(δ)=pδ log(1/δ)+O_m(δ) as δ decreases to zero. More explicitly, the high-tilt component is primitive because the critical p-cycle and defect-one m-return share a state and gcd(p,m)=1. Its analytic Perron tilt gives exponential concentration about the pressure derivative. Using shrinking density bands after the large-length limit identifies the Legendre transform as the entropy. The expansion gives δ=(c_m/p)z^(−1/p)+O_m(z^(−2/p)); hence h(δ)=pδ(log(1/δ)+1+log(c_m/p))+O_m(δ²).

## Exact first correction via uniqueness of cost-one tapes

For a closed transfer walk of length L let M be its long-gap count and d=qL−pM its cost. Each bi-infinite omitted path crosses every cut once, so the sum of gaps over one period is (q+1)L, even if names of the paths permute over the period. The sum of adjacent-gap excesses g+g'−m is L. The number of long–long adjacencies is 2M−L plus the number of short–short adjacencies, where short means any gap smaller than m−1. Subtracting the long–long contributions gives
`2d = p·(# short–short adjacencies) + (sum of excesses outside long–long adjacencies)`.
For d=1, p≥3 excludes short–short adjacencies. Each short gap g is then flanked by long gaps and contributes 2(g−1) to the remaining excess. There is exactly one gap of length 2; every other gap is 1 or m−1.

Pin the gap-2 start at 0, and let u_j be the short-start indicator modulo L. Every site has one incoming omitted edge and the gap-2 edge moves one incoming edge from site 1 to site 2, so
`u_j−u_(j−p)=1_(j=0)−1_(j=1)`.
Cost one implies L≡2 (mod p), since 2q≡1 (mod p). Thus gcd(L,p)=1, and u₀=1 determines the whole tape. The gap tape determines the paths and hence the canonical states. At L=2 the exceptional gap would land immediately on another short start, impossible. At every remaining admissible length L=m+jp there is already a cost-one loop of that length: the explicit m-return followed by j zero-cost p-cycles. Hence these are all cost-one tapes up to rotation.

Base the renewal equation at the critical state of the explicit m-detour. With that base, the m-return is a first return: splitting it would leave a cost-one subreturn of length at most 2, since every zero-cost subreturn is at least p. At each larger length the concatenation has at least two visits to the base and cannot be a first return from any rotation at that base. Thus the cost-one first-return count is exactly one. The first-return expansion is analytic near (x,μ)=(0,1), since removing the base leaves an acyclic zero-cost graph. It is
`1 = μ^(−p) + x μ^(−m) + O(x²)`.
Therefore c_m=1/p. The resulting entropy expansion is
`h(δ)=pδ[log(1/δ)+1−2 log p]+O_m(δ²)`.
Finite shortest-path reweighting and cost-0/1 first-return counts independently gave (1,1) at widths 5, 7, 9, 11 and 13.

## Width five: renewal and local limit

The [known width-five transfer CLT](https://github.com/eliottcassidy2000/math/blob/08dda040215be5a4f86a42a95ac0f7460d65c8d6/05-knowledge/results/kaczynski_sliding_clock_window_five_long_reports_clt_20261211.md) has an exact renewal interpretation at the canonical state 01210. Within the recurrent component, first returns have one excursion of each length/reward pair (3+j,1) and (5+3j,3+2j), j≥0. The first family leaves through 01021, can pass through 01201 and its self-loop, and returns through 01202. The second leaves through 01022, can loop along 01220→01120→00122→01220, and returns through 00121. This follows by direct application of the two transfer moves. The return equation is the sum of z^reward λ^(−length) over these two families, equal to 1. It gives c₅=1/3.

For a uniformly selected optimum after t shifts let X count omitted reports of span four, including the possible initial mark. Let μ and σ² be the first and second derivatives of log λ(exp u) at u=0; numerically 0.2878979334 and 0.2615599721. Uniformly in integer j,
\[
\sqrt{t}\Pr(X=j) - (2\pi\sigma^2)^{-1/2}\exp(-(j-\mu t)^2/(2\sigma^2t)) \longrightarrow 0.
\]
In fact a nontrivial Fourier tilt exp(iθ) could preserve the Perron radius only if all return phases equal exp(iφ·length) for a fixed time phase φ; this is the equality condition in the entrywise triangle inequality for a positive Perron vector. Returns (3,1) and (4,1) force φ and θ to vanish modulo 2π. All Fourier angles away from zero therefore have a uniform spectral gap. Near zero, the analytic Perron expansion is Gaussian to second order, with the initial mark only modifying the analytic prefactor. Fourier inversion, with the change of variable θ→θ/√t, gives the displayed uniform law. The same argument applies under any fixed positive tilt z.

## Reproducible counts

```javascript
function census(m,L){
  const k=(m+1)/2, start=[];
  const canon=s=>{const names=[];return s.map(x=>{
    if(!names.includes(x)) names.push(x);
    return names.indexOf(x);
  }).join(',')};
  function gen(s,c){
    if(s.length===m){start.push(s.join(','));return}
    for(let i=0;i<=c.length&&i<k;i++) if((c[i]??0)<2){
      const d=c.slice();d[i]=(d[i]??0)+1;gen([...s,i],d)
    }
  }
  gen([],[]);
  const T=new Map(start.map(w=>{
    const s=w.split(',').map(Number), a=s[0];
    const b=s.find(x=>s.indexOf(x)===s.lastIndexOf(x));
    return [w,a===b?[]:[canon([...s.slice(1),a]),canon([...s.slice(1),b])]];
  }));
  let v=new Map(start.map(w=>[w,1n])), out=[];
  for(let t=0;t<=L;t++){
    out.push([...v.values()].reduce((a,b)=>a+b,0n));
    v=new Map(start.map(w=>[w,T.get(w).reduce((a,y)=>a+v.get(y),0n)]));
  }
  return out;
}
console.log(census(5,5).join(',')); // 15,24,36,52,76,116
console.log(census(7,5).join(',')); // 105,180,300,492,804,1324
```

This concerns the sliding clock-report model. It is not a recurrence for the center column of Rule 30.
