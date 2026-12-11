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
