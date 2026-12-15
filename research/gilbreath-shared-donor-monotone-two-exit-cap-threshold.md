# One threshold always suffices for a common donor with two hot exits

Two [actual short windows](https://github.com/eliottcassidy2000/math/blob/385e0e86de40cf1a4913ec99de8bbc778927bd75/research/gilbreath_shared_donor_cold_reset.md) show why a cold run does not justify taking an independent product of its boundary heights. The [31-cell collar](https://github.com/eliottcassidy2000/math/blob/25f6c71f958c24d6e45e27c217822dac848838b0/research/gilbreath_31_cold_cells_shared_source_reset_counterexample.md) shows something sharper: the exact cold word and common signed contrast still need not decide the cap. For two exits with a common **additive** donor, that extra information has a universal shape: **at most one threshold bit**, regardless of the length or complexity of the supplied cold word.

## Two fixed boundary tapes prove the threshold theorem

Fix an interior C of nonnegative heights bounded by h. Let (a_j) and (b_j) list its left and right edge values through all its fold rows, planning no further step after the apex of C. Let S=sum a_j and T=sum b_j. The apex of a row (L,C,R) is exactly
```
|F(L)−G(R)|,
F(x) = |…||x−a_0|−a_1|…−a_last|,
G(x) = |…||x−b_0|−b_1|…−b_last|.
```
Indeed the two outside rays do not meet until all these independent edge comparisons have happened, and then meet once. Each ray map is 1-Lipschitz. Its output is x−its toll sum when x is at least that sum. Below that sum it is at most the largest toll: at its first crossing the output is at most that toll, and every following comparison of two numbers in [0,max toll] stays in that interval. This turns the [exact hot two-end toll rule](https://github.com/eliottcassidy2000/math/blob/c4584f3e17d59bd73f30fda1f5b7487dd05d09a9/research/gilbreath-two-hot-ends-exact-edge-sum-threshold.md) into a criterion that also covers the mixed hot/cold regime.

Suppose L=H−a and R=H−b with common H, on the domain where both are nonnegative. Put A=a+S and B=b+T, swapping ends if needed so A≤B. Consider any target cap c≥h.
- Up to H=A, both final heights are ≤c and so is their absolute difference.
- Between A and B the first final height is H−A; the second is G(H−b)≤c. Its **signed** excess (H−A)−G(H−b) is nondecreasing in H by the 1-Lipschitz property. It cannot breach on the negative side, so the absolute apex exceeds c exactly when this monotone signed excess exceeds c.
- From B onward the apex is the constant B−A, matching the signed excess at B.

Consequently the positive cap excess is nondecreasing along the common donor line. If B−A≤c, every admissible H passes, even when neither ray is in its hot linear regime. Otherwise there is one upper cutoff. It is located between A+c and min(B,A+c+max b_j): no breach through the former, and certainly a breach beyond the latter. Intersect with the admissible H domain as needed. This width is at most h. On an integer phase progression the cutoff can be found by binary search in that short interval, using only one edge list per comparison, not a symbolic refold of the full triangular region. The real output itself can wiggle below the cap; the monotonic claim is about the positive excess, not the whole height.

## How it reads the 31-cell example, without fitting its output

For Shannon's supplied frozen interior, the two edge lists each use only 0 and 2. There are 18 twos on the left and 20 on the right (checked directly in the replay). Thus A=42+36=78 and B=46+40=86. The two ray maps are 18 or 20 repetitions of x↦|x−2|, respectively. Below the relevant sum their values alternate 0 and 2 on the even progression. Because 78 and 86 are congruent modulo four, below 78 the two rays agree, despite their differing raw endpoint heights. H=80 gives residuals (2,2); H=82 gives (4,0); H=84 gives (6,2); H≥86 has difference 8. That is exactly the claimed H≤84 threshold, derived from the two boundary words alone. The actual prime tape establishes the supplied collar only; changing H synthetically is not a claim about neighboring real primes. The [unbounded fixed-depth hot boundary with frozen actual flank](https://github.com/eliottcassidy2000/math/blob/155a43b734c371984ac81e05607bc528464e60c8/research/gilbreath_unbounded_fixed_depth_with_frozen_actual_prime_flank.md) concerns a one-sided hot input, not the common additive motion assumed here.

## Why this is specific to two exits: exact dyadic dilation

Already (H,H,0,H+4), for H≥2, has **three** hot sites at cap one. Its final value is |H−4|, passing exactly on the middle band 3≤H≤5, not on an initial ray. This defect persists across arbitrarily many cold cells by an exact coarse-graining identity. Let I_t insert t−1 zeros between successive entries, where t is a power of two. Then for **arbitrary nonnegative** amplitudes
```
D^t I_t(x) = I_t(D x).
```
A length-(t+1) window aligned with coarse sites contains two endpoints and only zeros between, so its apex is their absolute difference. An unaligned window has only one interior pulse. All its fold values are 0 or its original amplitude, and its apex is that amplitude times a binomial coefficient of order t reduced modulo two, hence zero. Conversely a gap length t not a power of two has an odd interior binomial coefficient, and a one-pulse input breaks the identity there. Iterating the exact intertwining transports the three-exit pass band to arbitrary dyadic spacing. This is a free-input construction, not an example on actual primes.

Three archive perspectives: [the pure-interior dyadic endpoint shield](https://github.com/eliottcassidy2000/math/commit/56c768892d5fe423678fad750b2540d9aa41b816) is a related endpoint symmetry rather than a common-donor cap threshold; [Apéry reflected companions](https://github.com/eliottcassidy2000/math/commit/e8a1fac0eded55db6604575fa9670fa4883cda4d) distinguish a shared carry from independent lifts; [998001 digit carries](https://github.com/eliottcassidy2000/math/commit/96b9ea6b26abf28b7f85cc99f40c7fdf4ed9c142) highlight the distinction between an exact threshold and residues modulo a fixed modulus.

## Finite replay of the supplied collar and the dilation
```js
const C=[2,4,2,2,0,0,0,4,0,0,2,4,2,0,0,0,2,4,2,0,2,2,0,2,2,0,0,4,0,0,2];
const D=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
const F=(A,x)=>A.reduce((s,v)=>Math.abs(s-v),x);
function lists(x){let a=[],b=[];while(x.length){a.push(x[0]);b.push(x.at(-1));x=D(x);}return [a,b];}
const [a,b]=lists(C);
if(a.some(x=>x!==0&&x!==2)||b.some(x=>x!==0&&x!==2)||
 a.reduce((s,x)=>s+x)!==36||b.reduce((s,x)=>s+x)!==40)throw Error("collar drives");
for(let H=52;H<=120;H+=2){
 const val=Math.abs(F(a,H-42)-F(b,H-46));
 if(val!==(H<=80?0:H<=84?4:8))throw Error(H);
}
const dil=(x,t)=>x.flatMap((v,j)=>j+1===x.length?[v]:[v,...Array(t-1).fill(0)]);
for(let t=1;t<=64;t*=2)for(let H=2;H<=12;H++){
 const x=[H,H,0,H+4];let y=dil(x,t);
 for(let i=0;i<t;i++)y=D(y);
 if(String(y)!==String(dil(D(x),t)))throw Error([t,H]);
 while(y.length>1)y=D(y);
 if(y[0]!==Math.abs(H-4))throw Error([t,H,y]);
}
```
