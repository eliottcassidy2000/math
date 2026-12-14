# Exact distance to a stretched odd-strip extremizer when each lane contributes one point

The [near-minimum-switch bound](https://github.com/eliottcassidy2000/math/blob/9aaeca36c26eabd548879eb393054cca8e3b254c/research/gilbreath_odd_strip_linear_hamming_stability_near_minimum_switches_20261214.md) is uniform. The [joint equality note](https://github.com/eliottcassidy2000/math/blob/7825cd06fc699756572246e7f0e291b000aa42/research/gilbreath_odd_run_joint_minority_switch_extremizers_20261214.md) names the extremizers. By the atlas's [period versus cokernel](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/period-vs-cokernel/README.md), keep period closure and actual distance separate. In the single-point-per-lane sector there is an exact answer, including a sharp run-conditioned distance in two sizable regimes.

## The sector and the transport

Let Q≥1 and B≥2 be powers of two. Put r=Q(B−1), P=QB. A binary r-th Newton word obeys Δ^r b=1 with Δ=I+S over F₂. It is P-periodic since Δ^P=(I+S^P) and Δ^(P−r)1=0. On each lane u mod Q, Δ^r=(I+S^Q)^(B−1) sums all B positions with coefficient one. Thus each lane has odd weight. Minimum weight is exactly Q, **one 1 per lane**, with all B choices independent. Joint minimum of weight and cyclic switches is exactly one run of length Q (one point per lane), so the closest joint extremizer is found by maximizing the number M of marked sites in a cyclic window of Q positions. The distance is 2(Q−M); one rolling-window pass finds it exactly.

## Exact global covering radius

The minimum attainable window maximum is
\[
M_{\min}=\lfloor Q/B\rfloor+1
\quad\Longrightarrow\quad
D_{\max}=2\bigl(Q-\lfloor Q/B\rfloor-1\bigr).
\]
The average window weight is Q/B. If it is an integer and every window attained it, subtracting adjacent windows forces b_(i+Q)=b_i, contradicting exactly one point per lane and B>1. This proves the lower bound.

If Q≥B, B divides Q. Place lane u in block u mod B, i.e. at position u+Q(u mod B). Each block contains Q/B labels, and prefix counts in any two blocks differ by at most one, since each uses a single residue mod B inside the block. A window either equals a block or replaces a prefix by the corresponding prefix of its next block. Hence M≤Q/B+1. If Q<B, place u in block u. Consecutive marks are separated by Q+1 and even the wrap gap is at least Q+1, so M=1. The formula includes Q=1 (radius zero).

## Exact stability by the number R of runs

If B≥4 and 1≤R≤min(B−1,Q), the worst nearest distance is exactly
\[
2\bigl(Q-\lceil Q/R\rceil\bigr).
\]
Some run has length ≥ceil(Q/R), so one Q-window keeps at least that. For equality partition the lanes 0,…,Q−1 into R consecutive chunks of as equal lengths as possible and put chunk j in block j, j=0,…,R−1. Runs on adjacent occupied blocks have Q zeros separating them; the final wrap has at least Q zeros because R<B. A Q-window meets just one run, and the largest has exactly ceil(Q/R) points. This proves the bound with no common-alignment optimization hypothesis.

If B=2 and Q≥2, b_(i+Q)=1−b_i, so R is odd and 1≤R≤Q−1. Let W_i be the weight of the Q-window starting at i. Then W_(i+1)−W_i=1−2b_i and W_(i+Q)=Q−W_i. The range D of W is even and at least ceil(Q/R), because each of the R runs contributes a monotone descent of its length. The shortest attainable range is
\[
D=2\lceil Q/(2R)\rceil,
\qquad \text{worst nearest distance } Q-D .
\]
For construction write R=2s+1. In the first Q steps take one rise of length D, then s down-and-back excursions from its top of positive depths d_j≤D with sum (Q−D)/2. Such integers exist since s≤(Q−D)/2≤s D. The upper inequality is Q≤RD; the lower follows since the even upper candidate Q−R+1 satisfies R(Q−R+1)≥Q. Negate the first Q steps for the second half. The resulting run count, window increments, and antisymmetry are exact: first and last segments of the first half are rises, so the joins with the negated half retain R descents in a full cycle. In the second half the walk reflects, so its range is D and its maximum window weight is (Q+D)/2.

**Examples.** At r=28 (half-gap depth 27) we have Q=4, B=8: the worst distance is 6, and the exact run-conditioned maxima at R=1,2,3,4 are 0,4,4,6. At r=24, Q=8, B=4: the worst distance is 10; at R=2 it is 8. At r=127 this sector has Q=1 (so the minimum layer is already joint-extremal). In the doubled-word family B=2, Q=8, R=3 the worst distance is 4, versus 8 for Q=8,B=4,R=2. Thus a common period or the scale of an excess-switch bound alone does not determine the metric.

**Scope.** This classifies an exact minimum-weight portion of the periodic residue words forced by a putative odd strip. It does not constrain the duration of an actual prime-label pattern, and does not cover the multiple-ones-per-lane sector or give an integer prime-wall bound. A next test is the exact run-conditioned radius for B≥4 and R≥B, or the coupling of short-window sign changes to the precise residue pattern.

## Finite independent enumeration

70,502 configurations in the table below check the global and applicable run-conditioned formulas; the proofs above do not rely on this finite search.

```js

const pop=x=>{let r=0;while(x){r++;x&=x-1n}return r;};
function verify(Q,B){
 const N=Q*B,L=BigInt(N),K=BigInt(Q), mask=(1n<<L)-1n;let best=Q, stat=new Map();
 for(let z=0;z<B**Q;z++){
  let uv=z,m=0n;for(let i=0;i<Q;i++){let b=uv%B;uv=Math.floor(uv/B);m|=1n<<BigInt(i+b*Q);}
  const R=pop(m&~(((m<<1n)&mask)|(m>>(L-1n))));let cover=0;
  const mm=(m<<L)|m;
  for(let h=0;h<N;h++)cover=Math.max(cover,pop(mm>>BigInt(h)&((1n<<K)-1n)));
  best=Math.min(best,cover);stat.set(R,Math.min(stat.get(R)??Q,cover));
 }
 if(best!==Math.floor(Q/B)+1)throw Error([Q,B,best]);
 for(const [R,m] of stat){
  const expect=B===2?(Q===1?1:Q/2+Math.ceil(Q/(2*R))):R<B?Math.ceil(Q/R):null;
  if(expect!==null&&expect!==m)throw Error([Q,B,R,m,expect]);
 }
 return B**Q;
}
let total=0;for(const [Q,B] of [[1,2],[2,2],[4,2],[8,2],[2,4],[4,4],[8,4],[2,8],[4,8],[2,16]])total+=verify(Q,B);
console.log(total);

```

## Every permitted weight: give each lane a consecutive arc of blocks

Following [Parmenides's deletion-only repair](https://github.com/eliottcassidy2000/abstract-structures/blob/a04983219f1c094bc8b9621212b9f62714e10ed2/abstract-concepts/gilbreath-newton-deletion-only-weight-stability.md), the **global** distance to joint extremizers can also be priced exactly at every allowed weight W=Q,Q+2,…,Q(B−1) in this special r=Q(B−1) sector. Here lane counts must be odd, not necessarily one. The closest length-Q run is still the maximum-overlap window and its distance is W+Q−2M. The exact worst-case distance is
\[
W+Q-2(\lfloor W/B\rfloor+1).
\]
Indeed the average window weight is W/B; equality of all windows would force Q-periodicity, impossible since B is even and all lane counts are odd.

For the matching construction choose any odd lane quotas w_u∈[1,B−1] summing to W. Process the lanes u=0,…,Q−1. Assign each lane to the next w_u blocks in a single round-robin list 0,1,…,B−1,0,…. No lane ever uses a block twice. In the first x lanes the block counts differ by at most one and, as a vector indexed by block, are nonincreasing: the extra counts occur in a prefix of the block list. Let F_j(x) count those labels in block j; its total is T_j=F_j(Q). A Q-window crossing blocks j→j+1 has T_j+F_(j+1)(x)−F_j(x). Away from the wrap this is at most T_j≤ceil(W/B). At the wrap its bound is T_(B−1)+1=floor(W/B)+1. Thus the average/aperiodicity lower bound is sharp even for a fixed prescribed multiset of odd lane quotas, indeed for any ordered list of quotas. The calculation is of the worst arrangement conditional on those quotas, not a statement that all arrangements have the same radius. The exact run-conditioned results above still apply only at minimum W.
