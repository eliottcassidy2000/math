# Local normality on polylogarithmic windows still does not force Gilbreath’s lead

**Synthetic result.** Keep the genuine prime prefix through 19,999,999 and the wheel 105 or 1155. One can delay the first failure arbitrarily far while every gap, including the failing gap, is asymptotic to log n (site rank n). Nevertheless, for L=log₂ log n and an absolute constant C, every parity word of length b≤L−log₂ L−C in the **raw half-gaps** has fair frequency with relative error o(1) in **every interval of at least (log n)² consecutive starts within [n/2,n]**. The same assertion holds on any row of the binary difference array at depth d if b+d satisfies that bound. It does **not** assert normality on the deep right edge at a failing endpoint.

For global prefix counts, uniform fair frequencies hold after an adversary flips O(n (log log n)²/log n) raw bits, for b≤L−3 log₂ L−ω(n) and any ω(n)→∞. This gives a concrete separation from the [Granville model’s growing anti-diagonal result](https://github.com/eliottcassidy2000/math/blob/89238e7b047e4b920349ef181dc09ef633bf105f/research/gilbreath-granville-pair-weighted-drift-and-adaptive-edit-rate.md): even stronger raw-input statistics cannot be substituted for that deep-output statistic. The true primes and the [sieved model](https://arxiv.org/html/2612.17568v1) are not claimed to have a failure.

## Raise the short coding period without paying its length at the wall

Use the [fixed-wheel normality construction](https://github.com/eliottcassidy2000/math/blob/a9173e6a50af651a4cd52c89e01656cfd2910cc5/research/littlewood-gilbreath-late-wheel-failure-with-normal-mod4-words.md), with its guarded two-site modulation and exact binary second row on plateaus. Its proof only uses powers of two for the period and bounded popcount at the support endpoints; these are independent of the old schedule.

Instead start at H₀=Q, and choose:
```
J_j = Q times the largest power of two ≤ max(1,H_(j−1)/(Q sqrt(log(H_(j−1)+3))))
H_j = H_(j−1) + J_j
P_j = max(2, the largest power of two ≤ H_j/log(H_j+3))
m_j = M + ceil((2H_j−log(2H_j))/log 2).
```
In the P_j formula, interpret the largest power as 1 when the argument is below 1. Keep the same fixed guards, ramp beginning at 2^m_j+R+C₀ with C₀≥16, and plateau wheel residues 17 and 19. On plateau j choose the site residue word to repeat a cyclic de Bruijn word of order log₂ P_j; the modulation itself is still periodic with period P_j.

Here J_j≍H_j/sqrt(log H_j), P_j≍H_j/log H_j, and m_(j+1)−m_j→∞, so the ramps and guards fit. Uniformly between starts, old ordinary gaps differ from log n by O(log n/sqrt(log log n)) using the endpoints of each interval; the bounded modulation leaves this unchanged. By summation the site growth is n log n+O(n log n/sqrt(log log n)). **The finer two-term error of the slower original construction is not asserted here.**

At the old right-edge width 2^(m_j+1)−1+R, the original clipped-period Pascal lemma still gives a total cost O_(Q,R)(j+1+Σ_(i≤j)P_i) beyond the plateau half-gap H_j. Indeed each endpoint still has the form 2^m+c or 2^m+Q·2^e+c with bounded nonnegative c, and the binary cube proof depends on the popcount, not e. That cost is o(H_j) since J_i→∞ and P_i/J_i→0. The same first-failure pulse, the least permissible wheel-class half-gap exceeding the total driver sum by more than one, is consequently (1+o(1))H_j. Its gap is asymptotic to log n, and choosing j large makes the failure arbitrarily late. Finite insertion and translating the later sites preserve the word counts, up to splitting an interval into two periodic pieces and accounting for the one join.

## Local and global frequencies

For q consecutive raw parity bits, specifying a word specifies precisely two binary site words of length q+1. A cyclic de Bruijn word of order k≥q+1 therefore gives exact frequency 2^(-q) over a period. More generally, at depth d the length-b binary-block map from b+d raw bits has rank b, because one uniquely solves the raw bits in order from left to right once the first d bits are chosen. Thus all b-words have frequency 2^(-b) whenever b+d+1≤k.

Within [n/2,n+b+d], for large n all touched plateaus have log₂ P_j≥L−log₂ L−O(1). There is at most one ramp for all sufficiently large n because the ramp start exponents separate without bound; allowing two or one finite insertion changes only constants. Over any interval of W consecutive starts there, the count of each such word differs from W·2^(-b) by O(J_j+P_j+b+d): discard starts meeting a ramp or join, then count full periods exactly and discard each partial period. With W≥(log n)² this gives relative error O(L^(-3/2)) under the stated word bound, since J_j=O(log n/sqrt(L)) and 2^b=O(log n/L).

For global prefix counts use the same estimate on all stages with index ≥sqrt(n) and trivially charge the first sqrt(n)+O(b+d) sites. The order bound changes by only an absolute constant on this larger range. The sum of J_i and P_i is O(log n), so for b+d≤L−log₂L−C the absolute error is O(sqrt(n)+log n) uniformly. Editing m raw bits changes the count of a named raw b-word by at most bm, even if the edit is adaptive. After division by n·2^(-b), this additional relative error is O(2^b b L²/log n), which tends to zero in the stated edited range. No editing claim is made at arbitrary deeper d.

The lesson concerns the information needed in a proof: fair local transitions, even on all polylogarithmic raw windows and short difference rows, do not force any comparable density on the named deep dyadic edge. The missing transfer must use long-range structure or genuine prime arithmetic.

## Finite checks (JavaScript)

```js
function cyclicDeBruijn(k) {
  const a=Array(2*k+1).fill(0),w=[];
  function visit(t,p){
    if(t>k){if(k%p===0)w.push(...a.slice(1,p+1));return}
    a[t]=a[t-p];visit(t+1,p);
    for(let j=a[t-p]+1;j<2;j++){a[t]=j;visit(t+1,t)}
  }
  visit(1,1);return w;
}
let cases=0;
for(let k=2;k<=12;k++){
  const w=cyclicDeBruijn(k),N=2**k;
  if(w.length!==N)throw Error("period");
  for(let b=1;b<=k-1;b++){
    const counts=Array(2**b).fill(0);
    for(let i=0;i<N;i++){
      let x=0;
      for(let j=0;j<b;j++) x=2*x+(w[(i+j)%N]^w[(i+j+1)%N]);
      counts[x]++;
    }
    if(counts.some(z=>z!==2**(k-b)))throw Error("gap frequencies");
    cases++;
  }
}
let stages=0;
for(let Q of [105,1155]){
  let H=Q,m0=0;
  for(let j=1;j<=10000;j++){
    const J=Q*2**Math.floor(Math.log2(Math.max(1,H/(Q*Math.sqrt(Math.log(H+3))))));
    H+=J;
    const P=2**Math.max(1,Math.floor(Math.log2(H/Math.log(H+3))));
    const m=Math.ceil((2*H-Math.log(2*H))/Math.LN2);
    if(m<=m0)throw Error("schedule");
    if((P&(P-1)) || J%Q!==0)throw Error("lattice");
    m0=m;stages++;
    if(H>2**45)break;
  }
}
console.log({cases,stages});
```
