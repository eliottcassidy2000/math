# A direct sign cofactor gives unconditional two-color floors at almost all sublinear depths

**Theorem.** Fix 0≤u<v≤1 and δ>0. Let x_i be the modulo-4 sign bit of the i-th odd prime, and let Q be a nonzero binary sliding filter. Suppose Q divides 1+S^D over F₂ and write
```
     C=(1+S^D)/Q,     V=|supp C|.
```
If D≤N^(v−δ) and V≤N^(v/2−δ), then in each fixed power-rank band [N^u,N^v] of starts the word Q(S)x has ≫ log N/loglog N sites of **each** color. The result is uniform over filters and periods satisfying these bounds and is unconditional.

This uses a different cofactor charge from [the gap-shift test](https://github.com/eliottcassidy2000/math/blob/86782e7e10beb235bd9b8f1b1746b7ed8b219965/research/gilbreath_sparse_quotient_two_color_floor_near_dyadic_rows_20261214.md). There the extra factor 1+S kills the constant and each fault changes the subsequent sign phase; here the constant is kept as one known ± phase per block, and a charged fault is a **sign substitution**. The costs add to the prefix norm instead of multiplying it. In particular the local band need not satisfy an anchor-rank penalty times V². Use either test when its own charge is smaller.

## 1. Direct sign comparison, including the twist

Suppose y=Q(S)x differs from a chosen constant c at E of the output sites in the band. The identity is
```
   x_i + x_(i+D) = epsilon + (C(S)(y−c))_i,   epsilon=c C(1).
```
There are at most VE exceptional D-comparisons whose complete reads lie inside the band. Start at its first index A₀=ceil(N^u), and align the complete D-blocks there. Compare the j-th complete block with the first one, complemented if epsilon·j is 1. The Hamming cost is at most VE, uniformly in j: follow each of the D positions back along its residue class modulo D and charge a disagreement to a failed comparison on its path. The paths for different phases are disjoint. The relevant C translates have greatest start ≤i+D, so all comparisons used fit in the observed output band. This avoids inverse Pascal and does not integrate a gap defect into a long phase error.

In an output interval free of exceptional sites, the signs are D-periodic up to the fixed twist epsilon and hence exactly 2D-periodic there. A full 2D cycle can be chosen as two aligned D-blocks, provided the interval contains at least 4D sign ranks. Each of the two pieces differs in at most VE signs from the initial block up to its own global complement. The standard explicit-formula bound for prime signs, with β the supremum of real parts of χ₄ zeros, is
```
 |Σ_(i<n) (-1)^x_i| ≪_η (n+1)^(β+η),     β≥1/2.
```
Consequently the norm of any mean-subtracted partial sum of the fixed sign cycle is
```
 O_η((A₀+D+1)^(β+η) + VE).
```
Both halves and cyclic rotations cost only a constant factor; subtracting the mean costs at most the full cycle discrepancy already included in this bound. The plus sign here is what makes most depths accessible. The computation below verifies the identity and charge in 4,524 exact tests. At the identity level V is sharp for one isolated error: its comparison-error word contains the translated coefficient pattern of C whenever all those addresses fit. Such an isolated output error is attainable on a finite binary tape, by solving for the newest input bit using the leading coefficient 1 in Q.

## 2. From the additive charge to a quantitative floor

For contradiction let E≤c₀ log N/loglog N. Choose strictly interior physical log-rank exponents a<b in (u,v) with a>v−δ and close enough to v to have
```
 βa > max( β max(u,v−δ), v/2−δ ).
```
This is possible since β≥1/2 and u<v. Choose η>0 so small that the fixed surplus remains after inserting β+η in the first term. Cut the physical log window [a log N,b log N] at the E exceptional output addresses. The prime number theorem puts its ranks into the observed band for large N. One clean interior interval has log width ≫log N/(E+1), and it contains many times D ranks. Its sign period mean is o(1) by comparing endpoints with prime magnitudes of ratio tending to infinity, using full cycles up to O(D) residual signs, and the prime number theorem modulo 4.

Subtract the period mean. The preceding norm, after partial summation on the clean interval, bounds the local weighted prime race up to an unknown additive intercept by a fixed power below e^(βa log N). Apply the [frequency-scaled box filter, last section](https://github.com/eliottcassidy2000/math/blob/ce310348e9eb45e90e57f585683b2eaba1dd6477/research/fermat_robust_prime_rank_aperiodicity_finite_edit_spectral_filter_20261214.md#near-logarithmic-edits-via-frequency-scaled-boxes-and-a-normalized-polynomial). Its polynomial kills the intercept, the principal term and the competing zeros through frequency R≈E+1. Its norm exp(O((E+1)log(E+2))) is absorbed by the fixed power margin for c₀ sufficiently small. As in the [earlier filtered-word application](https://github.com/eliottcassidy2000/math/blob/c9be21462400abc85a5b583d1f153fa8a35584b1/research/fermat_prime_filtered_defect_floor_and_dependent_graph_seams_20261214.md), at β>1/2 retain a fixed sufficiently near-edge zero, and at β=1/2 retain the explicit prime-square marker after testing its nonconstant terms. Either surviving mode contradicts the spectral smallness. No attainment assumption on β is needed. The argument works for each choice of c independently.

## 3. Typical depths, not just a sparse special family

For the ordinary half-gap row h, Q=(1+S)^(h+1). At any dyadic D=2^k≥h+1 we have C=(1+S)^(D−h−1) and hence
```
    V=2^popcount(D−h−1).
```
Among h=0,…,2^k−1, the complementary integers D−h−1 run through all k-bit words exactly once. Fix τ<v and choose 1/2<μ<min(1,v/(2τ)). Taking the first dyadic D above N^τ (up to a factor 2), every depth h<N^τ with popcount(D−h−1)≤μk satisfies the theorem with a fixed margin δ>0. The number of discarded depths is at most D^H₂(μ), where H₂(t)=−t log₂t−(1−t)log₂(1−t)<1, by the binomial tail bound. Thus the two-color floor holds at **density one** among all depths up to any sublinear power of the band's upper endpoint, with a power-saving exceptional fraction. This does not assert the floor at every depth. For example near-dyadic depths can be covered by the gap-cofactor criterion even when the direct cofactor has a large binary weight.

The result improves the supply of each individual parity color on actual prime rows. It does not locate witnesses in every shorter moving interval, control an odd integer height, or meet the weighted Walsh energy required by the [void criterion](https://github.com/eliottcassidy2000/math/blob/1773362d497869c027f80a6214a43b77cbfa077c/research/gilbreath_orthogonal_void_certificates_cramer_and_rule90_20261214.md). Compare the [conditional arbitrary-mask result](https://github.com/eliottcassidy2000/math/blob/6442d9f70b6376bb79ca41f84619b384abad2b99/research/gilbreath_filtered_prime_parity_near_log_attained_zero_20261214.md), which uses a different analytic input to omit V.

### Exact finite comparison replay

```js
function replay() {
const conv=(x,m)=>{const k=m.toString(2).length-1,a=[];for(let i=0;i<=k;i++)if((m>>BigInt(i))&1n)a.push(i);return x.slice(0,x.length-k).map((_,i)=>a.reduce((v,j)=>v^x[i+j],0));};
const mul=(a,b)=>{let c=0n;for(;b;b>>=1n,a<<=1n)if(b&1n)c^=a;return c;};
const div=(a,b)=>{let q=0n;while(a&&a.toString(2).length>=b.toString(2).length){let k=BigInt(a.toString(2).length-b.toString(2).length);q^=1n<<k;a^=b<<k;}return a?0n:q;};
let seed=91,checks=0;const rnd=()=>{seed=(Math.imul(seed,1664525)+1013904223)>>>0;return seed>>>31;};
for(let D=1;D<=64;D++){
 const M=(1n<<BigInt(D))^1n, qs=new Set([1n,M]);let q=1n;
 for(let t=1;t<=D;t++){q=mul(q,3n);if(div(M,q))qs.add(q);}
 for(const Q of qs){
  const C=div(M,Q),V=C.toString(2).replace(/0/g,"").length;
  for(let t=0;t<12;t++){
   const x=Array.from({length:6*D+9},rnd),y=conv(x,Q),sy=conv(y,C);
   for(let i=0;i<sy.length;i++)if(sy[i]!=(x[i]^x[i+D]))throw Error("cofactor identity");
   for(let c=0;c<2;c++){
    const eps=(V&1)&c,E=y.reduce((s,b)=>s+(b!==c),0);
    for(let b=0;b<6;b++){let dist=0;
     for(let i=0;i<D;i++)dist+=+(x[b*D+i]!== (x[i]^((b&1)&eps)));
     if(dist>V*E)throw Error("phase block charge");
    }
   }
   checks++;
  }
 }
}
return checks;
}
if (replay() !== 4524) throw Error("census");
```
