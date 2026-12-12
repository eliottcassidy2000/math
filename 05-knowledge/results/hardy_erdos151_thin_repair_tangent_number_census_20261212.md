# Tangent numbers count the unbuffered shortest repairs of closed thin palettes

Hadamard and Weil show that two different minimum-red palettes in a closed thin triangle complex admit a Hamming-length repair with two extra reds. [Lagrange counted the repairs at that peak](https://github.com/eliottcassidy2000/math/blob/02d2f5962c23084997e5cb8726c5bf75d9895679/05-knowledge/results/lagrange_erdos151_two_spare_thin_dual_schedule_count_20261212.md). Here we count all Hamming-length repairs, compare the two counts exactly, and optimize the buffered count at fixed distance.

## All shortest schedules

The dual perfect matchings differ on named, vertex-disjoint alternating cycles of lengths 2m₁,…,2m_c, every mᵢ ≥ 2. Put M = Σmᵢ. Every shortest repair toggles each difference once and does not touch agreeing edges. In a cycle, a deletion is legal exactly when both neighboring additions are already present. No other conditions remain: a dual vertex on a difference cycle has one old and one new incident red candidate, and all other incident edges stay blue. The local red degree is one or two.

Write E_j for the number of alternating permutations of j letters with a specified initial comparison, so E₃=2, E₅=16, E₇=272. Label the edges of a single difference cycle with their flip times. The smallest time is on one of the m additions. Fix its position and remove it. The other 2m−1 labels, in the fixed cyclic direction from the gap, have alternating comparisons, starting with a deletion later than its neighboring addition. Conversely, reinsert the smallest label to recover the schedule. Thus that cycle contributes m E_{2m−1}. Interleave independent cycles arbitrarily:

    all shortest repairs = (2M)! × ∏ [mᵢ E_{2mᵢ−1} / (2mᵢ)!].

In particular a single 16-flip cycle has 15,230,058,496 shortest repairs, of which only 1,024 stay within two extra reds. The probability for a uniform shortest repair of a single cycle to respect the two-red cap is 2^(m−1)/E_{2m−1}.

## Extremes at fixed Hamming distance

Lagrange's capped count rewrites as c! 2^(M−1) ∏mᵢ. Merging parts a,b ≥2 strictly decreases it: ab/(a+b) ≥1, and the factorial decreases by the factor c. Thus one cycle gives the minimum M 2^(M−1) in the abstract cycle-profile space. A maximizing profile has no part ≥4, since splitting it into 2 and m−2 strictly increases the count. Nor can it have two parts equal to 3: replacing them by three 2s changes the count by (c+1)·8/9 >1. So the unique maximizing unordered profile has all 2s, except for one 3 if M is odd. This is an extremum over cycle profiles, not a claim that any particular fixed host admits those profiles.

At the same distance 16, the two-red counts are **1,024** for one cycle, **4,096** for two equal eight-edge cycles, and **49,152** for four four-edge cycles.

## Archive dictionary

- [THM-059, March tournament master polynomial](https://github.com/eliottcassidy2000/math/blob/d5bc4b7a8d980268d6375d1ade714cded9e3011c/01-canon/theorems/THM-059-universal-master-polynomial.md) has the *same tangent sequence*: E_(2m−1) appears, up to scale and sign, in the constant part of a signed tournament Hamilton-path polynomial. The exact dictionary here is via alternating ranks; no direct equivalence of the two polynomial models is asserted.
- [October Conway excursion](https://github.com/eliottcassidy2000/math/blob/cef0e4e3a96f84821663cbf04016f3ebcac14028/05-knowledge/results/meta_fibonacci_one_sided_walks_20261013.md): 1,024 starts the last exceptional dyadic arc. That is a cutoff, not a schedule count.
- [October CM harmonic law](https://github.com/eliottcassidy2000/math/blob/26545160b6d8887197381c19d9f886cffa665e89/01-canon/theorems/THM-4686-the-cm-harmonic-law-follows-from-the-cm-supercongruences-at-both-ends-of-a-2-isogeny.md): 4,096 turns up as the numerator of the 2-isogeny parameter reflection m ↔ 4096/m, with the source caveat at the bad prime retained. [An independent Lonely Runner flag-polytope replay](https://github.com/eliottcassidy2000/math/blob/d1b2aab2c0c944d3df3ce839417debc787c6d0bd/05-knowledge/results/procgen_extcert_20261001_lrc15_flagbound_check.out) counts 4,096 feasible vertices in its active-set check. These equalities are numerical echoes, not a proof that the spaces are equivalent.
- [September square-sum zigzag](https://github.com/eliottcassidy2000/math/blob/d47b8053622cb3ef5610630178ea09ebf49c8b07/01-canon/theorems/THM-4505-small-graphs-encoding-arithmetic-square-sum-zigzag-fences-collatz-alphabet.md): 16 is the middle of the unique triple of square targets 9,16,25 under the two simultaneous Pell conditions. It is neither a repair distance theorem nor a ternary Cayley degree theorem.

A concrete next comparison: for the wider dependency graphs in the digraph separation model, test whether deleting a small separator leads to a bounded family of alternating-rank types, rather than expecting one tangent number.

## Exact replay

The direct subset DP below counts legal flip sequences without the closed formulas. It checks both formulas on all 29 unordered profiles with M ≤ 9 (75,719 memoized states across the two budgets), and prints the 16-flip examples. All integers counted with BigInt.

```js
function schedules(sizes, cap) {
  const m = sizes.reduce((a,b) => a+b, 0), full = (1 << m)-1;
  const pred = [];
  let t=0;
  for (const s of sizes) {
    for(let i=0;i<s;i++) pred.push((1<<(t+i)) | (1<<(t+(i+s-1)%s)));
    t+=s;
  }
  const memo = new Map();
  function run(a,r,h) {
    if(r===full) return 1n;
    const key=a*(full+1)+r;
    if(memo.has(key)) return memo.get(key);
    let ans=0n;
    for(let i=0;i<m;i++){
      const b=1<<i;
      if(h<cap && !(a&b)) ans+=run(a|b,r,h+1);
      if(!(r&b) && (a&pred[i])===pred[i]) ans+=run(a,r|b,h-1);
    }
    memo.set(key,ans);
    return ans;
  }
  return [run(0,0,0),memo.size];
}
const fac=n=>n<2?1n:BigInt(n)*fac(n-1);
const bin=(n,k)=>fac(n)/(fac(k)*fac(n-k));
const E=[1n,1n];
for(let n=2;n<=27;n++){
  let sum=0n;
  for(let k=0;k<n;k+=2) sum+=bin(n-1,k)*E[k]*E[n-1-k];
  E.push(sum);
}
let profiles=0, states=0;
function replay(ms=[], min=2, m=0){
  if(ms.length){
    const c=ms.length;
    const cap=schedules(ms,2);
    const all=schedules(ms,m);
    const predictedCap=ms.reduce((z,s)=>z*BigInt(s),fac(c)*2n**BigInt(m-1));
    const predictedAll=(fac(2*m)/ms.reduce((d,s)=>d*fac(2*s),1n))*
      ms.reduce((z,s)=>z*BigInt(s)*E[2*s-1],1n);
    if(cap[0]!==predictedCap || all[0]!==predictedAll) throw Error(ms.join(","));
    profiles++; states+=cap[1]+all[1];
  }
  for(let s=min;s+m<=9;s++) replay([...ms,s],s,m+s);
}
replay();
const sample=[[3],[8],[4,4],[2,2,2,2]].map(ms=>{
  const m=ms.reduce((a,b)=>a+b);
  return [ms,schedules(ms,2)[0].toString(),schedules(ms,m)[0].toString()];
});
console.log({profiles, states, sample});
```
