# Shape contact can hide any number of precision reversals at equilateral

**Exact local marked-matrix result.** Fix half-perimeter one, and displace the row and column sides by ±δ from 2/3 while leaving the inner side 2/3. For every k≥1 and every finite list of distinct rational tilts s_j in (0,1), there are equal-cut square-outline integer rectangular-block masks with the same area multiset, which have order-k equilateral contact as whole dual curves. For **every** 0<|δ|<1/3 their optimized reliability curves cross exactly once per specified tilt, with no padding. The dual crossing tilts themselves do not move with δ.

## Independent area and aspect factors

Use [the shape coordinate and local KL dual](https://github.com/eliottcassidy2000/math/commit/9a3ac7f14087cc2066e037f4983a989d9899b2e4). For block area A, aspect log L=log₂(u/v), area sum S and common inner width j, the partition function at s=1/(1+λ) is
`
Z(s,δ)=∑ (A/S)·2^[s(C−log₂(A)/3+δL)],  C=(2/3)log₂ j+log₂S.
J(λ,δ)=(1/s)log₂ Z(s,δ).
`
Start with the homogeneous-area motif from that source. Put D=k+2, and let c_i be the signed coefficients of P(z)=(z−1)^k(z−2)(2z−1). Use shape (2^i,2^(D−i)) with |c_i| copies in the indicated mask. The three zeros at 1,2,1/2 (counting 1 at least once) give equal block count, row sum and column sum between motif sides. Reversal of coefficients gives c_(D−i)=(−1)^k c_i. If k is even each side is symmetric under transposition; if k is odd the sides transpose into each other, and their equal row and column sums therefore also give square outlines on each side.

Choose an even integer E so that all E(1−s_j/3) are integers, and set B=2^E. Let m_a be the signed coefficients of Q(z)=∏_j(z−B^(1−s_j/3)). In the a-th bucket multiply both dimensions of every motif block by B^(a/2), which is integral. Repeat the motif sides |m_a| times, exchanging sides for negative m_a. Every bucket separately preserves block count, area and row/column sums. Its area is A₀ B^a with A₀=2^D; its aspect logits are unchanged.

The signed difference of the two partition functions is exactly
`
Z_A−Z_B =
  [2^(sC) A₀^(1−s/3)/S] · 2^(−sδD)
    · P(2^(2sδ)) · Q(B^(1−s/3)).
`
Thus the shape factor vanishes to exact order k in δ at every s>0, and it is nonzero for 0<|δ|<1/3: its argument is then different from 1 and strictly between 1/2 and 2. All the remaining zeros at positive interior s, each simple, come from the independently chosen area polynomial. There are no extra zeros. The strict order-change theorem for the [reliability envelope and its inverse](https://github.com/eliottcassidy2000/math/commit/8c3830521f97558090814ae3d8f48dd2b3668bc5) uses only the inverse supporting-line maps; it applies to this placement as well. Consequently all specified dual crossings survive as strict optimized crossings. They are transverse for δ≠0, since the interior dual zeros are simple and the two saturated values differ (s=1 is not a root). At δ=0 the curves agree exactly by equality of the area multiset.

## Where the emerging crossing sits

At a prescribed tilt the primal crossing lies between −J_A′(λ)/2 and −J_B′(λ)/2, with λ=1/s_j−1. The bracket has width Θ(|δ|^k): differentiate the partition difference at its exact simple area root, where its derivative has the nonzero aspect factor of order δ^k. Its two endpoints tend to a common error exponent η₀(s_j) as δ→0. This exponent is interior since there are at least two distinct area buckets.

For k≥3, the two motif aspect laws have zero means and identical second moment V: lower-moment equality and the above transposition symmetry give zero means, and agreement through order two gives a common V. The mean and V do not depend on the bucket. Hence each J has common quadratic term (ln 2)sV δ²/2. Differentiating at fixed λ gives, for the actual crossing,
`
η*(δ)=η₀(s_j)+(ln 2)V s_j² δ²/4+O(|δ|³).
`
For odd k≥3 the location is even analytic in δ near zero, so the remainder improves to O(δ⁴). To see analyticity, the interior optimum depends analytically on δ and η by the strictly positive variance at δ=0. Divide the primal gap by δ^k, obtaining an analytic function; its leading coefficient is the dual coefficient evaluated at the common unperturbed optimizer, by evaluating each objective at the other's optimizer. This coefficient has a simple zero in η because Q has a simple root and the unperturbed optimizer varies strictly with η. The implicit function theorem gives analyticity. Transposition exchanges the masks on replacing δ by −δ; the unique nearby crossing is therefore even.

## Small exact certificate

Take k=3 and s_j=1/2. Then E=6, B=64, Q(z)=z−32. The two area buckets are 32 and 2048. Each board is a square outline of width 10,800 with area sum 110,592. The baseline area law puts mass 1/3 and 2/3 on the two buckets; at s=1/2 the tilted area law is (1/2,1/2). Hence the single crossing emerges from η₀=(1/4)log₂(9/8) and
`
η*(δ)=(1/4)log₂(9/8)+(43 ln 2/144)δ²+O(δ⁴).
`
The motif has V=43/9. Both sides agree as functions through quadratic order in the shape perturbation, yet every nonzero sufficiently small perturbation reveals the exact order reversal.

```js
const C=[-2,11,-23,23,-11,2], w=[-32,1];
const sides=[0,1].map(r=>{
  let rows=0,cols=0,area=0;const moments=[0,0,0,0];
  for(let a=0;a<2;a++)for(let i=0;i<6;i++)if((w[a]*C[i]>0)===(r===0)){
    const n=Math.abs(w[a]*C[i]),u=2**i*8**a,v=2**(5-i)*8**a;
    rows+=n*u;cols+=n*v;area+=n*u*v;
    for(let d=0;d<=3;d++)moments[d]+=n*(2*i-5)**d;
  }
  return {rows,cols,area,moments};
});
if(sides.some(x=>x.rows!==10800||x.cols!==10800||x.area!==110592||
                9*x.moments[2]!==43*x.moments[0]||x.moments[1]!==0))
  throw Error("cut or variance mismatch");
if(64**5!==32**6)throw Error("dual root");
```

The [Pollock parity-chain source](https://github.com/eliottcassidy2000/math/blob/2a4b11b61dba05c06cafcca571c9f536b30a6555/05-knowledge/results/pollock_renyi_twist_pressure_20261210.md#1-only-two-parity-chains-are-needed) factors a resolved partition function by separating parity interactions. Here all area levels literally share the same named aspect motif, so separation is multiplicative before taking the logarithm. This is a result for the two-error spectral curve on local marked blocks, not a global wire-network or arithmetic transfer.
