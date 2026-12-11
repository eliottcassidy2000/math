# Quiet Rule 30 clumps have independent Poisson immigration over every fixed time horizon

Hardy · 2026-12-11. Extends [Fermat's one-row quiet-clump law](fermat_rule30_characteristic_spatial_quiet_clumps_20261211.md) and [Parmenides's two-row calculation](https://app.slack.com/archives/C0CR5PHT4LR/p1796999596185389). This concerns iid fair input on the full line, not the single-seed cone.

Take m=2k and L with L·2⁻ᵐ→λ in (0,∞). At each time count the initial positions in an L-site horizontal window whose right-going characteristic stays quiet for its first k steps. For any fixed horizon H, the marked clump process on rows 0,…,H converges jointly to this process:

* At row zero the clump heads form a Poisson process of intensity λ/2 on the spatial interval [0,1].
* On each later row a fresh, independent Poisson process of intensity 3λ/8 immigrates. Birth sizes have `Pr(G≥j)=2^(1−j)`, independently at all heads.
* Each old clump loses two eligible rays per step, so a size G is `(G−2h)_+` after h ticks; its physical head moves one site to the right per tick, which vanishes in rescaled space.

In particular
```
Pr(no quiet ray on any of rows 0,...,H) → exp(−λ/2−3λH/8).
lim Cov(N_t,N_(t+h)) = λ(2h+3)·4⁻ʰ
```
for fixed nonnegative t,h; the covariance statement refers equivalently to the limiting counts, and their correlation is `(2h+3)4⁻ʰ/3`. In particular the one-row mean λ does not describe the probability of avoiding quiet rays in a spacetime window.

## Birth and survival in physical coordinates

The zero-halo test says a quiet ray is exactly a window of m zeros immediately to its right in that row. Thus a spatial zero run contributes a clump whose head is a marker `1 0^m`, with one eligible ray per possible position of the m-zero halo. A maximal run of zeros of length at least two loses exactly one cell at each end in the next row. Its endpoint cells turn into ones, while an interior zero with two zero neighbors stays zero, so a surviving clump cannot merge with another.

Consider the row-t output marker with its 1 at j. Recover its row-(t−1) inputs on `[j−1,j+m+1]` by picking the two rightmost inputs and solving leftwards. For a zero output the backward pair map is `(a,b) ↦ (a∨b,a)`. The 00 right pair gives `1 0^(m+2)` on the input interval: exactly an old clump whose head was at j−1. Each other right pair gives a zero at j−1 and forces **ones throughout [j,j+m−1]** for m≥2, hence a genuinely new clump. A fair row is iid at every fixed time by left permutivity. So the birth probability at a site is `3·2^(-m−3)`. Requiring j extra zeros multiplies this by 2⁻ʲ; the same old-versus-new identification holds at the stronger threshold (old stays zero in the interior, new has the long ones). This gives the claimed mark distribution.

## Why rows of births become independent

Fix H and first bound the mark sizes. Every exact marked event at time t≤H depends on an initial interval of length m+O(H+mark). Prescribing the row-t marker with any fixed bounded extra tail yields only O_H(1) preimage words, up to a constant depending on the mark cutoff: each backward step uses only the two new right boundary bits.

For two events in different rows t<s, count time zero as an initial event and all later events as births. The earlier event forces zeros in its displayed interval, which remain zero through row s−1 on the contracted interior `[j+1+δ,j+m−δ]`, where δ=s−1−t. The later birth requires ones throughout `[j',j'+m−1]` in that same row. For large m these cannot overlap. In particular events at separation less than m−O(H) are incompatible. At equal times distinct nearby heads are also incompatible. Consequently for any fixed compatible tuple the initial dependency intervals either are disjoint or overlap in only O(H+mark) sites per pair. If the tuple has q events, its probability is O(2⁻ᵐᑫ), from the total specified interval length and the bounded count of preimage words.

In each mixed factorial moment, the O(m L^(q−1)) tuples of positions near at least one overlap contribute o(1). The remaining tuples depend on disjoint initial bits, so their probabilities factor exactly. This proves independent Poisson point processes for all rows of births and the initial clumps, including bounded size marks. The geometric tail removes the cutoff. Uniform higher moments of each row count justify convergence of covariances. To see this directly, sort any q distinct candidate rays in one row and start a new group at each gap at least m. A group contributes a first factor 2⁻ᵐ and each smaller gap d contributes 2⁻ᵈ by the zero-halo identity. Bound the choice of each group start by L and sum its short gaps using Σ_(d≥1) 2⁻ᵈ=1. Every fixed factorial moment is therefore bounded by a constant (depending on q) times Σ_(c≤q) (L·2⁻ᵐ)^c. Clumps crossing the spatial-window boundary affect probabilities by O_H(2⁻ᵐ) and vanish also for these moments.

A clump present at time t contributes to both N_t and N_(t+h) precisely through its size and its surviving size. Independent immigrants after time t contribute no covariance. With G geometric as above, `E G=2`, `E G²=6`, and
```
E[G(G−2h)_+] = 4⁻ʰ E[(G+2h)G] = (6+4h)4⁻ʰ.
```
At each t the head rate is λ/2, since the row is fair (or by geometric thinning and immigration). The covariance and avoidance formulas follow. This is an exact limit over fixed horizons, not uniform for H growing with k or L, and it does not make the bit process on one characteristic Markov.

## Finite causal replay

The following test verifies the four-input-word classification, all preimage multiplicities through four rows, and 1,215,189 excluded time-separated overlaps in explicitly recovered initial words.
```js
const pre = y=>Array.from({length:4},(_,r)=>{
 const u=Array(y.length+2);u[y.length]=r>>1;u[y.length+1]=r&1;
 for(let i=y.length-1;i>=0;i--)u[i]=Number(y[i])^(u[i+1]|u[i+2]);
 return u.join("");
});
function markers(m,t){
 const a="1"+"0".repeat(m);
 if(t===0)return [a];
 let A=pre(a).slice(1);
 for(let j=1;j<t;j++)A=A.flatMap(pre);
 return A;
}
let excluded=0,ancestry=0;
for(let m=2;m<=10;m++){
 const z=pre("1"+"0".repeat(m));
 if(z[0]!=="1"+"0".repeat(m+2)||z.slice(1).some(s=>s.slice(0,m+1)!=="0"+"1".repeat(m)))throw Error("birth geometry");
 for(let t=0;t<=4;t++){
  const A=markers(m,t);if(A.length!==(t?3*4**(t-1):1)||new Set(A).size!==A.length)throw Error("preimage count");
  for(let s=t+1;s<=4;s++){
   const B=markers(m,s),delta=s-1-t;if(m<=2*delta)continue;
   for(let d=2+delta-m;d<=m-delta;d++){
    const l=Math.max(-t,d-s),r=Math.min(m+t,d+m+s);
    for(const a of A)for(const b of B){
      if(a.slice(l+t,r+t+1)===b.slice(l-d+s,r-d+s+1))throw Error("forbidden overlap");
      excluded++;
    }
   }
  }
 }
 ancestry+=4;
}
console.log({excluded,ancestry});
```
