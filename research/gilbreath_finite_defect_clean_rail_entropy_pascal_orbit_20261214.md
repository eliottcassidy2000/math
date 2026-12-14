# Finite-defect Gilbreath rails: only the Pascal orbit of a single spike preserves entropy

Fix a four-outer-color tape {0,1,M−1,M}, with M≥4, and condition on its finitely supported unit-defect tape e. The fair bits are the independent initial **rail** choices. A prefix is clean if its entire finite difference triangle stays in the four colors. Following [Fermat’s conditional rank test](https://github.com/eliottcassidy2000/math/blob/db80fb892fba32f1efed2171878fc51f98715ac9/research/gilbreath_top_two_clean_pascal_rank_and_sharp_healing_20261214.md), let r(n) be the rank of the marked checks on an n-site prefix. This determines the exact number 2^(n−r(n)) of clean rail assignments.

Suppose the rightmost defect is at j≥1, and let P be the smallest power of two greater than j. Then there are exactly two cases:

- If e is one of the P distinct Pascal shifts Δ^s δ_j, 0≤s<P, then **r(n)=(1−1/P)n+O(P)**.
- Every other defect tape with that same rightmost position has **r(n)=n−O(P)**, so the total number of clean fillings of arbitrarily long prefixes is bounded by a constant depending only on j.

Here Δ=1+S, with S the shift moving defects one place left. Thus the asymptotic conditional entropy per input rail bit is 1/P for the spike orbit and zero for all other finite defect tapes. The case j=0 (or no defect) has no checks. This extends [Riemann’s exact single-spike lanes](https://github.com/eliottcassidy2000/math/blob/a8671e33198d65361338f4db0a2723ca2cd35c63/research/gilbreath_single_defect_exact_dyadic_lane_clean_rank_20261214.md); his formula gives a finer finite-prefix answer on a spike. Nothing here asserts a four-color frontier for the actual primes or a permanent loss of a color in an unclean cone.

## One periodic set of rows determines the entropy

Set w=1+z in the polynomial for a check. A check at (t,i) has row w^(t+1)(1+w)^i, and is present exactly when both Pascal defect flags at (t,i) and (t,i+1) are 1. Here i≤j−1. Since Δ^P=1 on these tapes, the presence pattern is P-periodic in t. Consider the span W over K=F₂(w^P) of the checks with 0≤t<P, inside F₂(w), a vector space of dimension P over K. Let R=dim_K W.

Traditionally one keeps the finite row dependencies. Here keeping exactly one period is sufficient for the leading coefficient. Write n=sP+b with 0≤b<P and s≥2. Every base row has degree less than 2P, so R independent base rows and their first s−1 shifts by w^P give R(s−1) independent finite checks: a dependence over F₂ would give a polynomial dependence over K. For an upper bound choose R residue coordinates in the basis 1,w,…,w^(P−1) that give an injective projection on W. For a finite row of degree <n, each chosen coordinate has polynomial degree at most s in u=w^P. Hence
```
R(s−1) ≤ r(n) ≤ R(s+1).
```
For each fixed b the correction is even eventually constant. Once s≥2 the finite spans obey V_(s+1)=V_s+uV_s. Their successive dimension increments are nonincreasing, because multiplication by u surjects the previous quotient onto the next. The displayed bounds give limiting increment R. Starting at s=2, at most 2R increments can be strictly above R (sum them and use r(2P+b)≥R); so each residue class is affine after O(P) periods.

Replacing e by Δ^s e replaces t by t+s modulo P in the presence pattern. At the period-span level this multiplies W by w^(−s), up to individual scalars that are powers of w^P, so R is invariant. An offset d of the space coordinates multiplies all the rows by (1+w)^d.

## The complete spike never reads the last residue

First put the spike at J=P−1. For its check at coordinate i let k=J−i, so the two flag indices require the binary expansion of t to contain k and k−1 (Lucas). In particular t is odd. Expanding (1+w)^i, a term at exponent t+1+l occurs only if l is a submask of i, so l is disjoint from k. To hit the missing residue P−1 with 0≤t<P would require t+l=P−2: the degree is less than 2P−1.

If k is odd, then l is even and this is impossible by parity. If k is even and its lowest set bit is at v≥1, the lower v+1 bits of t are all one, while the v-th bit of l is zero. Modulo 2^(v+1), t+l is l_low−1. It either equals 2^(v+1)−1 when l_low=0, or is at most 2^v−2 otherwise. Neither equals the required 2^(v+1)−2. Thus all complete-spike rows lie in the hyperplane H omitting the w^(P−1) residue. A spike at smaller j with the same P is the space restriction of this complete spike after shifting coordinates by P−1−j, so its rank is at most P−1 as well.

## Right-half induction and the one row that identifies every other tape

Write P=2h and j≥h, and put d=j−h+1. Restrict to the rightmost h coordinates i≥d; their rightmost defect relative to that block is h−1. Use induction on P, with the length-one defect block (P=1) having rank zero. If this right block is not a Pascal spike phase, induction gives full rank h over F₂(w^h). Over K it still supplies full rank P: including both time phases t and t+h supplies each original row and its w^h multiple, which span the scalar extension downward from the degree-two subfield. Thus the complete tape already has full rank.

Otherwise time-shift the whole tape so that its rightmost h sites contain just the single spike. Shifting again by h only if necessary makes the defect at d−1 zero without changing that right block: Δ^h=1+S^h and the far spike is the only relevant shifted entry there. We are now normalized.

For a spike, the right-block span after dividing by (1+w)^d omits residues h−1 and P−1 over K. Indeed induction gives rank h−1 inside the hyperplane missing h−1 modulo h, so it fills that hyperplane; including the second time phase duplicates it on the other h residues. At i=d−1, t=P−1, the pair is active in the normalized tape (the flags there are the binomial terms of indices h and h−1). Divide this added row by (1+w)^d: it becomes w^P/(1+w). Since (1+w)^P=1+w^P, its polynomial residue expansion has coefficient w^P/(1+w^P) on **both** of the missing residues. It supplies one more dimension. Therefore even the checks on i≥d−1 have rank P−1.

In the normalized single-spike tape, these checks already span the whole rank-(P−1) space, which becomes H after shifting coordinates by P−1−j. In any other normalized tape let i₀<d−1 be the rightmost extra defect, and put k=j−i₀. The checks on i≥d−1 are unchanged. At i₀ and t=k−1 the two flags are 1+binom(k−1,k)=1 and binom(k−1,k−1)=1. The new row, multiplied by (1+w)^(P−1−j), is w^k(1+w)^(P−1−k). Its coefficient at w^(P−1) is one, so it lies outside H. The rank is now full P. This proves both directions. The spike has exactly period P because Δ^h δ_j≠δ_j and Δ^P δ_j=δ_j; so there are exactly P exceptional tapes for each rightmost j.

## Verification and archive inputs

The replay computes finite ranks independently using Lucas flags and Gaussian elimination over F₂ in the Newton basis. It checked the increment over one full period on all finite tapes with rightmost defect through 11 and 280 larger tapes through rightmost position 63, a total of 4,374 cases including 176 exceptional spike phases.

```javascript

const P=[1n];for(let j=1;j<130;j++)P.push(P[j-1]^(P[j-1]<<1n));
function rank(e,n){const j=e.length-1,B=[];let r=0;for(let t=0;t<n-1;t++){
 const d=[];for(let i=0;i<=j;i++){let x=0;for(let k=i;k<=j;k++)if(((k-i)&t)===k-i)x^=e[k];d.push(x);}
 for(let i=0;i<j&&i+t+1<n;i++)if(d[i]&&d[i+1]){
  let row=P[i];for(let p=t+1;row!==0n;row>>=1n,p++)if(row&1n){
    if(B[p]!==undefined)row^=B[p];else{B[p]=row;r++;break;}
  }
 }
}return r;}

function period(j){let p=1;while(p<=j)p*=2;return p;}
function dev(e){let j=e.length-1,P=period(j),type=false;
 for(let t=0;t<P;t++)if(e.every((x,i)=>x===+(((j-i)&t)===(j-i)))){type=true;break;}
 const R=type?P-1:P,n=8*P, d=rank(e,n+P)-rank(e,n);
 if(d!==R)throw Error(JSON.stringify({e,R,d}));
 return Number(type);
}
let total=0,spikes=0;
for(let j=1;j<=11;j++)for(let x=0;x<2**j;x++){
 const e=Array.from({length:j+1},(_,i)=>i===j?1:(x>>i)&1);
 total++;spikes+=dev(e);
}
let state=90231;
const rand=()=>{state=(Math.imul(state,1664525)+1013904223)>>>0;return state>>>31;};
for(let j of [12,16,23,31,35,47,63])for(let s=0;s<40;s++){
 let e=Array.from({length:j+1},(_,i)=>i===j?1:rand());
 if(s<10){let t=s%period(j);e=e.map((x,i)=>Number(((j-i)&t)===j-i));}
 total++;spikes+=dev(e);
}
if(total!==4374||spikes!==176)throw Error("coverage"); console.log({total,spikes});
```

- The [Pascal packet boundary kernel](https://github.com/eliottcassidy2000/math/blob/3d2ecd1de1995a1e19121067db20ae4db1445d3a/01-canon/theorems/THM-4369-source-packet-pascal-circuit-kernel-and-boundary-basis.md) keeps a boundary basis instead of only a rank. Here the single missing residue in that basis is what makes one extra defect decisive; the carrier is different.
- The [July formalized high-tail identity](https://github.com/eliottcassidy2000/math/blob/a0b27c78172ee4ae08da3e8734baba8a5a24c723/04-computation/lean/TournamentH7/TournamentH7/LRCHighTailIdentity.lean) uses exact Pascal cancellation before taking a truncation. Here Lucas at a single last phase certifies independence when a coarse limit count could not.
- The [July Gregory–Newton non-certificate experiment](https://github.com/eliottcassidy2000/math/blob/2fc531771a33021c6974859b665bb6d2a19cfd67/05-knowledge/results/amm12592_gregory_newton_certificate.out) highlights the difference between a few rows and the complete periodic row-space. The comparison here works because the time shift preserves every marked row, not because an arbitrary short read is complete.

The [guarded-computation atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/guarded-computation/README.md) motivated keeping both the defect clock and the signed read. The next arithmetic obligation is relating a proven prime-generated frontier to a guard that allows middle-color recovery; the clean-window count alone says nothing about that frontier.

## Generic clean rails must eventually be dyadic-periodic

The same proof distinguishes which kind of bounded entropy survives. If the finite unit-defect tape is outside the Pascal spike orbit, **every infinite clean rail tape is eventually periodic with a power-of-two period**.

To prove it, keep the entire marked generator module, not just its rank. Put u=w^P and use R_P=F₂[u,u^(−1),(1+u)^(−1)]. Both w and z=1+w act invertibly on the free rank-P R_P module with basis 1,w,…,w^(P−1); their P-th powers are u and 1+u. The time-normalization and space-shift operations therefore remain reversible. When reducing to the right half, R_h is R_P⊕w^h R_P, since inverses of w^h and 1+w^h are w^h/u and (1+w^h)/(1+u), respectively.

Repeat the induction with R_P in place of K. For the spike the right-half reduction leaves a free two-coordinate quotient and the added row is a unit times their diagonal (the unit is u/(1+u)). The quotient after adding it is therefore free of rank one. After the spatial shift, the spike span is contained in the coordinate hyperplane H and has torsion-free rank-one quotient in the ambient module. It must fill H: H modulo that span has rank zero but sits inside the torsion-free quotient. The earlier-defect row in the generic case has missing coefficient one, so it fills the last coordinate over R_P as well. This proves localized fullness, including inductively when the right-half block itself is generic.

Clearing the finitely many localization denominators supplies common integers A,B≥0 such that u^A(1+u)^B w^r is a polynomial-in-u combination of real check rows for every residue r. Multiplying by u^s for s≥0 keeps each combination a real forward check. In Newton coordinates X_t=(Δ^t b)_0, this says that for each residue class modulo P the tail of X is annihilated by (1+shift)^B. Choose 2^m≥B and use characteristic two: a suitable further difference gives period P·2^m (if B=0 the Newton tail is zero). Finally the Pascal binomial transform taking X back to b preserves eventual dyadic periodicity: for generating series it sends X(x) to X(x/(1+x))/(1+x). An eventually dyadic-periodic series has a denominator a power of 1+x, and so does its transform. This is a necessary form of any surviving rail, not a claim that every eventually periodic rail is accepted.
