# Short-window carry depth: a reciprocal-phase accelerator

[Euler's finite-depth budget](https://github.com/eliottcassidy2000/math/blob/e80ba5092acd0cf239dd558ff252a0d3aba4fa64/research/hardy-littlewood-short-window-finite-carry-depth-budget.md) discards all depths above R at widths H=X^β with β>1/(R+2). The remaining geometric rounding can be improved on both sides of the product aℓ^j. For a fixed prime tuple and its marked position n+c outside the tuple, retain first R depths in the middle band Y<ℓ≤X/Y, Y=exp(√log X). Write J=R+1. For R≥2 the same original error bound holds whenever

    β > Θ_J := max(1/(J+4), 37/(42J+91), 7/(9J+12)).

The first thresholds for two, three, four and five retained depths are 7/39, 7/48, 37/301, and 37/343, respectively. For first depth alone, the square-divisor estimates in [Pandey's squarefree-interval proof](https://arxiv.org/html/2401.13981v2#S2.SS1) give a stronger separate input: there is an absolute η>0 for which β>1/5−η suffices. We use his upper bounds for *large-square divisors*, not merely the existence of squarefree integers. All estimates are transfers for actual localized prime counts, not estimates of their main term.

## The dyadic bound for each fixed discarded power

Put x=X+c≍X. For fixed j≥2, count pairs (a,d) with d>Y, a d^j in the marked window (x−H,x]. No primality condition is needed for this bound. If d lies in a dyadic range d≍D, put A=X/D^j, so a≍A. The admissible a for fixed d lie in an interval of length O_j(H/D^j) ending at x/d^j. Dually, d lies in an interval of length O_j(HD/X) ending at (x/a)^(1/j). Thus the volume term in either coordinate is O_j(H D^(1−j)). If an interval has length ≥1, this volume term already absorbs its rounding term. Otherwise the count is bounded by volume plus an Erdős–Turán discrepancy for the corresponding ending fractional parts. Boundaries can be included by widening the tested arc and taking a limit.

For a phase of length N with kth derivative of size λ, the derivative estimate used for k=2,3,4 is

    |Σ e(f(n))| ≪ N λ^(1/(2^k−2)) + N^(1−2^(2−k)) λ^(−1/(2^k−2)).

For k=2 this is the [standard second derivative test](https://doi.org/10.1017/CBO9780511661976); k=3,4 follow inductively from ordinary van der Corput differencing by choosing the differencing length comparable to λ^(−1/(2^(k−1)−1)). In the ranges where the length would be outside [1,N], the trivial bound is dominated by the displayed estimate. Apply the same test to each harmonic h of the phase and choose the Erdős–Turán truncation at K≈λ^(−1/(2^k−1)) for λ≤1. The sum of h^(−1−1/(2^k−2)) is bounded; the positive-exponent sum supplies K^(1/(2^k−2)). This gives discrepancy

    O(N λ^(1/(2^k−1)) + N^(1−2^(2−k)) λ^(−1/(2^k−2))).

For the d-phase N=D and λ≍X/D^(j+k). Write D=X^s. The two resulting exponents, using ≲ for ranges of constant multiples, are

    k=2: (1−(j−1)s)/3,           (−1+(j+2)s)/2;
    k=3: (1+(4−j)s)/7,           (−1+(j+6)s)/6;
    k=4: (1+(11−j)s)/15,         (−2+(2j+29)s)/28.

For d≤X^(1/(j+4)) use rounding directly. Its total is ≪_j H Y^(1−j)+X^(1/(j+4)). For j=2,3,4 one may round through X^(1/(j+3)), then use k=3 until s=3/(3j+4), and k=2 until s=1/(j+1). At the switch the third last term and the second first term both have exponent 7/(9j+12); the third first term there is smaller. Justified by the linearity of the exponents, the endpoint checks suffice.

For j≥5, use k=4 from 1/(j+4) to 6/(6j+13), k=3 until 3/(3j+4), and k=2 until 1/(j+1). At the first switch the fourth last term and the third first term equal 37/(42j+91). The fourth first term there is 79/(15(6j+13)), which is smaller. At the second switch the third last term and the second first term equal 7/(9j+12). On every interval the other endpoints are bounded by Θ_j. In these permitted ranges λ≤1 at the stated derivative order.

Finally, once D≥X^(1/(j+1)), use the complementary a-phase with k=2, λ≍D/A². Its discrepancy terms are (AD)^(1/3) and A D^(−1/2), both decreasing with D for j≥2. At the balance point their exponents are 2/(3(j+1)) and 1/(2(j+1)), both ≤Θ_j. If A²<D, just round over a: then A≤X^(1/(2j+1))≤X^Θ_j. From the start of the nontrivial dyadic ranges D≥X^(1/(j+4)), the volume term is O(H X^(-(j−1)/(j+4))). Summing gives, for fixed j,

    #pairs ≪_j H Y^(1−j) + (X^Θ_j + H X^(-(j−1)/(j+4))) log X.

The first term can be estimated by an integral starting at Y; only the stated rounded tail is used.

## Summing discarded depths and the stronger square case

For R≥2 use the fixed-j result for j=J,J+1,J+2; Θ_j decreases. For the remaining j≥J+3 use Euler's elementary uniform bound, whose power of X is at most X^(1/(J+4))≤X^Θ_J. Its other power of H is at most H^(1/2+1/(2(J+3))). Summing logarithmic weights over depths leaves o(H/(log X)^A) for every fixed A if β>Θ_J, except for the original middle-band endpoint error. Therefore the all-depth identity gives the same O(H/log^(k−1/2)X) normalization for a fixed k-prime tuple.

For R=1, do not bound the exponents separately. A repeat in a middle-radix column requires d²|n+c for a prime d>Y; the entire discarded weight of that column is ≤log(X+|c|). In the proof of Theorem 1.1 in [Pandey, §2.1](https://arxiv.org/html/2401.13981v2#S2.SS1), there are fixed positive η,η' such that on a window H₀≍X^(1/5−η), the dyadic count of d having some a with a d² in the window is O(H₀ X^(−η')) for D≳H₀ X^(−η'). In that range d²≫H₀, so each d contributes O(1) pairs; summing over dyadic ranges only costs a logarithm. Below that split, the direct count for d>Y is O(H₀/Y+H₀ X^(−η')). Tiling a longer window by windows of this size and bounding the last part by a full tile gives the necessary o(H/(log X)^A) for every fixed A, after the log weight. This is why the squarefree-interval bound transfers even though many actual twin centers have small square divisors. It does not follow merely by subtracting the headline squarefree main term.

The [nested-prefix carry forecasts](https://github.com/eliottcassidy2000/math/blob/68a2024ef2171e51a649983278b122e81e9a8a73/research/hardy-littlewood-localized-middle-carries-power-width-rectangles.md) are therefore valid with less depth than the elementary rounding guideline. The prime forecasts remain open. Neither the new thresholds nor the older ones are claimed necessary.

### Exact check of the affine exponent book

```js
for(let j=2;j<=100;j++){
 const t=Math.max(1/(j+4),37/(42*j+91),7/(9*j+12));
 const E=(k,s)=>Math.max(
  (1+(2**k-1-j-k)*s)/(2**k-1),
  (-1+(j+k+(1-2**(2-k))*(2**k-2))*s)/(2**k-2));
 const a=3/(3*j+4), b=1/(j+1);
 const strips=j<=4?[[3,1/(j+3),a],[2,a,b]]:
  [[4,1/(j+4),6/(6*j+13)],[3,6/(6*j+13),a],[2,a,b]];
 for(const [k,l,h] of strips)if(l>h||Math.max(E(k,l),E(k,h))>t+1e-14)
  throw Error([j,k,l,h,t]);
 if(Math.max(2/(3*(j+1)),1/(2*j+1))>t+1e-14)throw Error(j);
}
```
