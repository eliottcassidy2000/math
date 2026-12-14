# A quantitative Gaussian law for the Rule 90 diagnostic read budget

**Scope:** independent fair frozen comparison signs, and the two synthetic output channels at precision 16. Neither those signs nor the size of this diagnostic read is asserted to obey this law on actual primes.

Let N=2^m, T=N(N+1)/2, L=3^m, and B the mod-16 query budget of the [two-channel diagnostic](https://github.com/eliottcassidy2000/math/blob/ad6a2e4657c8a9018da259815e1c6b1ed7a3c580/research/gilbreath_all_precision_optimal_adaptive_sign_reads_period_three_diagnostics_20261214.md). By the [independent-hole theorem](https://github.com/eliottcassidy2000/math/blob/0ffc30452cf0539cdedca0c37efe140a7aae4b73/research/gilbreath_mod16_diagnostic_read_budget_independent_steinhaus_holes_20261214.md), B is L plus a sum of independent Steinhaus weights of side n_k=2^k−1, with multiplicity 3^(m−1−k), for 1≤k<m. In particular E B=(T+L)/2 and Var B=(T−L)/4.

**New:** for m≥2 the standardized budget has Kolmogorov distance O(N^(−1/5)) from a standard normal. Its *exact* third central moment is

    E[(B−E B)^3] = −(3/4) Σ_(k=1)^(m−1) 3^(m−1−k) Σ_(t=0)^(k−1) binom(2^k−2^t,2).

Thus its standardized skew is −6√2·m/N+O(1/N). At N=16 there are 55 random read indicators, with mean budget 108.5, variance 13.75 and third central moment −40.5. The near-mean value 108 from the published prime packet does not test a prime limit law.

## One hole: expose the right endpoints

For a hole of side n, represent a cell by the nonzero polynomial
`P_(i,d)=X^(i−d)(1+X)^d` over F₂, with 0≤d≤i<n. Its support indexes the seed bits in the corresponding Pascal stencil, with rightmost bit i. Write χ(P) for the product of independent fair signs indexed by the 1-coefficients of P. A cell read is (1−χ(P))/2. The centered hole weight is −1/2 times the sum of the χ(P). Distinct cells have distinct polynomials, giving the familiar pairwise independence.

Order the seed by increasing i. The unscaled martingale difference D_i is Σ_d χ(P_(i,d)); it contains a factor equal to the new fair sign ε_i. For fixed i, the i+1 polynomials have distinct *least* degrees, so they are linearly independent and all i+1 Walsh signs are jointly fair and independent in the unconditional measure. Hence E D_i^4=3(i+1)^2−2(i+1), giving Σ E D_i^4=O(n³).

The predictable variation V of the unscaled sum satisfies

    V − n(n+1)/2 = 2 Σ_i Σ_(d<e≤i) χ(P_(i,d)+P_(i,e)).

Put l=i−e and g=e−d. The polynomial in this sum factors exactly as

    X^l (1+X)^d Q_g(X),    Q_g=(1+X)^g + X^g.

Both Q_g(0) and Q_g(1) equal 1, so a collision forces l and d individually equal. For powers of two g, Q_g=1. For every other g the least positive degree of Q_g is 2^v₂(g) and the greatest degree is g−2^v₂(g), by binary Lucas. Those two degrees recover g. Thus the **only** repeated pair characters come from different power-of-two gaps in the same (l,d)-slot. For h≥0 put b_h=0 when h=0, otherwise b_h=1+floor(log₂ h). Orthogonality now gives

    Var V = 4 [ binom(n+1,3)
                + Σ_(t=0)^(n−2) (t+1) b_(n−1−t)(b_(n−1−t)−1) ].

In particular Var V=O(n³), since the added sum is O(n² log²(2n)). This is a collision count for right-endpoint exposure, not a bound based on cell-wise independence alone.

## Across all holes: the normal bound

Concatenate the martingale exposures across the independent holes. For the unscaled sum the total variance is A=T−L, and each of `Σ E D_i^4` and `Var V_total` is at most a constant times

    Σ_(k=1)^(m−1) 3^(m−1−k) (2^k−1)^3 = O(N³).

Variance of the full predictable variation adds because the holes use independent seeds. Since A is of order N², the two terms in the fourth-moment form of Haeusler's martingale normal bound are O(N³/A²)=O(1/N); see [Mourrat, equation (1.3), p=2](https://projecteuclid.org/journals/bernoulli/volume-19/issue-2/On-the-rate-of-convergence-in-the-martingale-central-limit/10.3150/12-BEJ417.pdf#page=2) for the exact inequality. Its exponent is 1/5. Multiplying by −1/2 and standardizing changes neither the claimed distance nor the limiting normal law. The same argument gives O(n^(−1/5)) for one growing hole.

## Third moment: only Frobenius triangles survive

A product of three of the distinct nonzero cell characters has nonzero mean precisely when its polynomials sum to zero. In any such triple, divide by the common X and (1+X) powers, taking the coordinatewise minima. Each factor can divide at most one remaining term: if it divides two it divides the third, contradicting the minimum. The two factors must go to different terms, since otherwise two terms are 1 and cancel, leaving a nonzero third. Thus the normalized triple is `{1, X^g, (1+X)^g}`, with equal positive exponents by comparison of degrees, and g must be a power of two. Conversely all these triples work by binary Frobenius. At side n each scale g contributes binom(n−g+1,2) choices of the common powers. The triple appears in 6 ordered versions, and the factor (−1/2)^3 gives the coefficient −3/4. Repeated cells cannot contribute to the third centered moment.

Summing over independent holes gives the formula. For n=2^k−1, the inner sum is (k/2)4^k+O(4^k), since Σ_(t<k) 2^t <2^k. Summing the geometric series with ratio 3/4 after reindexing by m−1−k gives a total triple count N²m/2+O(N²). Use Var B=N²/8+O(N+3^m) to obtain the stated standardized skew.

## Exact replay

The predictable-variation formula was checked for n=1,…,96 by directly hashing every pair polynomial with the same right endpoint. The triple formula was checked for n=1,…,16 by direct xor membership among all distinct cell polynomials. This replay is independent of asymptotic probability bounds.

~~~js
const bin2=(n)=>n*(n-1)/2, bin3=(n)=>n*(n-1)*(n-2)/6;
const pow=[1n];
for(let i=1;i<=96;i++)pow.push(pow[i-1]^(pow[i-1]<<1n));
for(let n=1;n<=96;n++){
 const C=new Map(), F=new Set();
 for(let i=0;i<n;i++)for(let d=0;d<=i;d++){
  const z=pow[d]<<BigInt(i-d);F.add(z);
  for(let e=d+1;e<=i;e++){
   const x=z^(pow[e]<<BigInt(i-e));C.set(x,(C.get(x)||0)+1);
  }
 }
 let extra=0;
 for(let t=0;t<n-1;t++){
  const b=1+Math.floor(Math.log2(n-1-t));extra+=(t+1)*b*(b-1);
 }
 if([...C.values()].reduce((u,c)=>u+c*c,0)!==bin3(n+1)+extra)
   throw Error("predictable variation");
 if(n<=16){
  const p=[...F];let got=0,pred=0;
  for(let i=0;i<p.length;i++)for(let j=i+1;j<p.length;j++)got+=+F.has(p[i]^p[j]);
  for(let g=1;g<n;g*=2)pred+=bin2(n-g+1);
  if(got!==3*pred)throw Error("third-moment triples");
 }
}
~~~

**Three borrowed mechanisms.** [Erdős #25 face-local spectral budget](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/erdos25-face-local-joint-residue-spectral-budget.md): condition on the actual earlier endpoint data before measuring spread. [Centered cohort spectral scarcity](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gauss-signature-spectral-lift-to-panel-repair.md): first classify equal signatures, then count centered collisions. [Biased parity information loss](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-biased-parity-global-tv-one.md): disjoint seed banks tensorize but repeated views of one seed do not. None supplies independent or sufficiently mixed hole seeds for actual primes. That is the separate arithmetic obstacle.
