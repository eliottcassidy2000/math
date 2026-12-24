# First-spill two: exact reverse fence through eight extra odd moves

2026-12-24. Extend [the exact three-extra-odd fence](https://github.com/eliottcassidy2000/each-problem/commit/a2d066a74603b6391cee436fba9c5dd9fa3b2040) for a positive odd n with first non-one accelerated valuation 2 after k≥1 ones. Let y be that named odd spill endpoint.

**Theorem.** For n>130, a smaller positive odd ancestor of y within k+9 accelerated odd moves exists exactly on 3084 of the 6561 ternary residues mod3^8 listed by the finite generator below. In fact all new residue classes first occur by seven extra odds, and the set factors mod3^7 with 1028 killed residues out of2187. Combined with the previous first-spill-only conditions, this leaves at most 1159/8748=0.1324874 relative density among odd starts for this necessary criterion. The independent [30-step synchronized post-spill dyadic join](https://github.com/eliottcassidy2000/each-problem/commit/b195de762e8a04f7bf1f0d50a4295a248debb8f6) then reduces the combined fraction to about 0.1111521 by CRT. No unconditional density or convergence claim.

## 1. The early branching obstruction is stronger than the factor-four estimate

Write R_a(z)=(2^a z−1)/3 and w=z+1. The literal reverse receipt of y is R₂ then k copies of R₁, ending at n. These are componentwise minimal legal valuations along that particular path. Any shorter competitor remains at least the original corresponding vertex, which is ≥n. At a first divergence the legal exponent increases by an even 2s, s≥1. If the original next shifted state is w, the new shifted state is

    w' = 4^s w − 2(4^s−1)/3.

Suppose the deviation happens before that receipt's final step. There is at least one further original R₁, hence 3|w. For s=1 the new w'≡1 mod3, i.e. the unshifted vertex is divisible by3 and has **no** odd inverse predecessor at all! Larger s≥3 increase w to at least 64w−42. Even if every remaining inverse step used the minimum factor 2/3, and eight extra steps were allowed, the final shifted coordinate is at least (2/3)^8(64(n+1)−42)>n+1.

The only remaining early divergence is s=2, giving w'=16w−10≡2 mod3, so the unshifted vertex is 1 mod3. Its next legal exponent is at least 2, and in shifted coordinates R₂ multiplies twice the R₁ factor and subtracts 2/3. If that next step exists, the final shifted coordinate under even the most favorable remaining path is at least

    (2/3)^8 [32(n+1)−20] − 2/3 > n+1  (n>130).

If it does not exist the endpoint was already larger. All inequalities use the maximum eight extra moves; fewer cannot beat the same lower bound. Therefore every successful competitor in the stated budget either passes through n, or diverges exactly at its final original odd step. This is the gain over the earlier mere factor-four argument.

## 2. Finite terminal bank

At the final original step the competitor takes exponent 1+2s rather than 1, giving the actual odd positive starting point x_s=4^s n+(4^s−1)/3. Include s=0 for the unmodified path through n. At most eight further inverse odd moves are possible. For r such moves with valuation sum A and exact intercept C (update C_i=2^(a_i) C_(i−1)+3^(i−1)), the final ancestor is

    (2^A 4^s n + 2^A(4^s−1)/3 − C)/3^r.

Legality is exactly the numerator divisibility by 3^r, which implies all previous divisions: reduce the recurrence modulo 3^(r−1) and continue backwards, since powers of two are invertible. All intermediate odd values are positive given a positive initial actual endpoint, because integral R_a maps positive odd legal inputs to positive odd outputs.

For r≤8 the bound C/2^A≤(3/2)^r−1 follows by replacing every prefix exponent sum by its lower bound i in the normalized intercept expansion. If the total slope 2^(A+2s)/3^r is >1, then the final ancestor is ≥n whenever n exceeds [(3/2)^r−1]/[1−3^r/2^ceil(r log₂3)]. Across r=1..8 the maximum ceiling is 130. Equality of slope is impossible. Thus for n>130 only strict slopes less than one need consideration. This requires s≤2, bounds A, and leaves a finite bank. Each such word gives one residue class mod3^r, and the strict upper height cutoff for actual descent is at most zero in the enumerated bank.

Replay outputs cumulative killed cardinalities mod3^8:
2187,2916,2916,2997,2997,3033,3084,3084 at r=1,...,8.
The additions at r4 are n=10 mod81 (R₂,R₂,R₁,R₁ through n); r6 introduces four fresh classes mod729, including two final-step replacements; r7 introduces seventeen fresh classes mod2187. No new class is introduced at r5 or r8. The exact code reconstructs each word and residue.

```js
const R=8,N=3**R,marks=new Map();
let maxCut=0,excludeCut=0;
for(let r=1;r<=R;r++){
 let high=2**Math.ceil(r*Math.log2(3));
 excludeCut=Math.max(excludeCut,Math.ceil(((1.5)**r-1)/(1-3**r/high)));
 for(let s=0;s<=2;s++){
 function dfs(i,A,C,w){
   if(i===r){
    let M=3**r,z=(4**s-1)/3,D=2**A*4**s,U=2**A*z-C;
    if(D>=M)return;
    let x=0;for(;x<M;x++)if((D*x+U)%M===0)break;
    maxCut=Math.max(maxCut,Math.floor(U/(M-D)),0);
    for(let y=x;y<N;y+=M)if(!marks.has(y))marks.set(y,{r,s,w,x,M});
    return;
   }
   for(let a=1;2**(A+a+r-i-1+2*s)<3**r;a++)
      dfs(i+1,A+a,2**a*C+3**i,w.concat(a));
 }
 if(2**(r+2*s)<3**r)dfs(0,0,0,[]);
 }
 console.log(r,marks.size);
}
if(marks.size!==3084||maxCut!==0||excludeCut!==130)throw Error("bank");
```

Independent exact reverse-tree enumeration on all 1,234 eligible seeds n=131..9999 reproduced the bank, pruning only when even the minimum remaining exponents cannot reach below n. The cutoff n>130 is harmless for hypothetical least-counterexample purposes; small seeds can be verified directly.

## 3. Density and existing independent post-spill test

The first-spill-two entrance has dyadic density 1/4 among odd starts. Every fixed k guard is CRT-independent of the ternary residues. The infinite union over k is justified by the geometrically small initial-ones tail. The reverse fence leaves (1/4)*(3477/6561)=1159/8748. The post-spill synchronized thirty-step dyadic join removes another 172911376/2^30 of each fixed k family, and hence is independent of this named ternary residue bank. Their remaining combined necessary fraction is (1159/8748)*(1−172911376/2^30)=0.1111521451... of odd starts. This is stronger than either finite architecture separately. At nine extra odds the early-divergence penalty 32 can first become affordable, so this proof's structural cutoff cannot simply be carried further.

Archive lenses: [first-entry current](https://github.com/eliottcassidy2000/math/commit/95b55e703be284d4a61b3fc91268dd6b68e594e1), [source-preserving retries](https://github.com/eliottcassidy2000/math/blob/7aa86d85a019c1b5744e217af7c38e608234b470/05-knowledge/results/session97_overnight_arithmetic_carriers_20261029/controllers/SOURCE_PRESERVING_RETRIES.md), and [exact-time congruence transfer](https://github.com/eliottcassidy2000/math/blob/2d0e3384419d0bd0b5cc9ea14fcdac7411b2cd2c/research/euler-collatz-exponential-first-hit-full-congruences.md). The stronger obstruction is an actual ternary nonunit dead branch, not just a real scaling estimate. This is a bounded reverse fence for one named spill with unbounded initial ones; ordinary Collatz remains open.
