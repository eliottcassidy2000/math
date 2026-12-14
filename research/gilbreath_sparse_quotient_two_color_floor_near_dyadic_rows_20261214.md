# Sparse quotient masks push the two-color floor past square-root depth

Write x_i for the mod-four bit of the i-th odd prime, g=(1+S)x for the half-gap bit word, and let Q be a nonzero binary sliding filter, allowed to vary with N. Suppose Q divides 1+S^D in F₂[S], and put

`B=(1+S)(1+S^D)/Q,     W=number of nonzero coefficients of B.`

**Theorem.** For every fixed δ>0, if D W²≤N^(1−δ), both values of Q(S)x occur at least c_δ log N/log log N times in its first N positions, for all sufficiently large N. Constants are uniform in Q and D. More locally it holds in a fixed power-rank band [N^u,N^v] when W²·max(D,N^u)≤N^(v−δ), with constants allowed to depend on the band. One may also use the [known short-period criterion](https://github.com/eliottcassidy2000/math/blob/c9be21462400abc85a5b583d1f153fa8a35584b1/research/fermat_prime_filtered_defect_floor_and_dependent_graph_seams_20261214.md) independently; the two ranges are not identical.

For the ordinary half-gap row h, take Q=(1+S)^(h+1) and D the least power of two at least h+1. Then W=2^popcount(D−h) by Lucas. In particular W=2 on rows h=2^k−2^j, 0≤j<k, so these families, including h=2^k−1, reach D up to any fixed sublinear power of N, not just a sub-square-root power. More generally the binary weight of D−h, not only the row depth, prices the allowed range.

## Proof

Fix a proposed majority value c and let E count deviations of Qx from c in the observed full prefix or band. First assume the whole prefix has E deviations. Then

`(1+S^D)g = B(Qx−c)`

because B(1)=0. Each of the E deviations contributes at most W nonzero shift positions, so there are at most W E genuine gap-shift disagreements in the prefix where all the reads fit. A D-block of gaps aligned to the anchor differs from the first D-gap motif in at most W E positions: follow each position backward along its own residue class modulo D and charge its first comparison break. The paths for the D phases are disjoint. The claim in a local band follows by measuring E there and anchoring the backward paths at the beginning of that band, with one refinement: the anchor must lie at rank O(N^u+D), and the resulting analytic condition is `W²·max(D,N^u)≤N^(v−δ)`. If the band starts later than that permits, use the short-period theorem instead. Alternatively the full-prefix hypothesis of few deviations alone already yields a contradiction from any log-window inside the allowed range. All statements about local bands below use the refined condition.

A clean output interval forces sign period 2D: apply (1+S^D)/Q to its constant value, so x_(i+D)−x_i is a fixed bit whenever both sites and the necessary translates are interior. Two such shifts cancel. In a clean aligned period the actual signs therefore split into two copies of a length-D motif, with independent overall signs. Compare each to the anchored actual sign segment starting at the same phase. Every mutated gap position changes only the sign of the next piece; hence each cyclic partial sum has modulus
`O_η((1+WE)(D+N^u)^(β+η))`
in the local-band version, where β≥1/2 is the mod-four Dirichlet zero supremum. For the full prefix replace D+N^u by D+1 (the anchor is the first actual period). The bound follows from at most O(1+WE) signed interval sums of the actual signs in the aligned anchor block via the standard explicit-formula bound. The centered periodic discrepancy costs only another constant factor. This is the point at which sparse quotient masks preserve better rank norm than the trivial O(D).

Suppose E≤c₀ log N/log log N. Choose a fixed numeric log band with exponents strictly between 1−δ and 1 (or v−δ and v for the refined local condition), and also inside the prescribed rank band. Cuts at offending outputs split it into at most E+1 intervals. There is a clean log window of radius ≫ log N/(E+1), after shrinking the longest one to avoid its edges. The full sign mean m in this window tends to zero: over an interior pair of endpoints whose physical magnitudes have ratio tending to infinity, the ordinary prime number theorem and the mod-four prime number theorem make the actual mean o(1), whereas the possible partial period contributes at most 4D signs. The latter is negligible since the prime ranks exceed N raised to a fixed exponent strictly bigger than the period exponent. This argument does not require a relative saving in each anchored partial sum when β=1.

After partial summation on the clean window the centered weighted prime race, less an unknown additive intercept, is bounded by the preceding partial-sum bound times O(log N). Since β≥1/2, W(D+1)^β≤O((D W²)^β) in the full-prefix case; use the corresponding refined inequality in a local band. Absorb E and the logarithms with a sufficiently small power. Normalization by x^β now gives an exponential saving exp(−ε log N) with fixed ε>0. Apply the [frequency-scaled box filter](https://github.com/eliottcassidy2000/math/blob/ce310348e9eb45e90e57f585683b2eaba1dd6477/research/fermat_robust_prime_rank_aperiodicity_finite_edit_spectral_filter_20261214.md#near-logarithmic-edits-via-frequency-scaled-boxes-and-a-normalized-polynomial) on this clean window: its normalized polynomial kills the intercept, auxiliary principal pole, and competitors. Its norm is exp(O((E+1) log(E+2))), absorbed by the saving for c₀ small. The selected fixed mode survives; in the critical case use the same tested square correction. This contradicts the smallness, separately for c=0 and c=1.

**Scope.** This gives a quantitative parity result on the actual prime tape and a wider depth range for named rows. It does not convert odd height to unit height or rule out the growing mod-three height-3 bridge. It does not use inverse Pascal propagation of a sparse mask.

## Replay of the exact defect transfer

```js
function replay(){
const conv=(x,m)=>{const n=m.toString(2).length-1,a=[];for(let j=0;j<=n;j++)if((m>>BigInt(j))&1n)a.push(j);
return x.slice(0,x.length-n).map((_,i)=>a.reduce((r,j)=>r^x[i+j],0));};
const mul=(a,b)=>{let c=0n;for(;b;b>>=1n,a<<=1n)if(b&1n)c^=a;return c;};
const div=(f,q)=>{let a=0n,n=q.toString(2).length;while(f&&f.toString(2).length>=n){const k=BigInt(f.toString(2).length-n);f^=q<<k;a^=1n<<k;}return f?0n:a;};
let seed=1,checks=0;const bit=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>31;};
for(let D=1;D<=96;D++){
 const M=(1n<<BigInt(D))^1n,qs=new Set([1n,M]);let p=1n;
 for(let j=1;j<=D;j++){p=mul(p,3n);if(div(M,p))qs.add(p);}
 for(let q of qs){const B=mul(div(M,q),3n);
  const W=B.toString(2).split('1').length-1;
  for(let tr=0;tr<18;tr++){
   const x=Array.from({length:5*D+42},bit),g=conv(x,3n), y=conv(x,q);
   const a=conv(y,B);if(a.some((v,i)=>v!==(g[i]^g[i+D])))throw Error('defect identity');
   for(const c of [0,1]){
    const E=y.reduce((r,v)=>r+(v!==c),0);
    if(a.reduce((r,v)=>r+v,0)>W*E)throw Error('defect count');
   }
   checks++;
  }
 }
}return checks;
}
if(replay()!==9954)throw Error('census');
```
