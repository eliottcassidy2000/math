# Five Collatz junctions and sharper six-tetrahedron obstructions

## 1. Norms on all five lifted Collatz junctions
This extends the [parent's exact six-branch lift](https://github.com/eliottcassidy2000/math/commit/571ef9c1409c0a4b464e33a395b0bfe7e02df198) from checking the six inputs to checking every merge. Its common root is 20+3^40 t. At the earlier junctions 125, 80 and 44 the shift is zero modulo 9, since on each synchronized pair ray it is divisible by 9. The original lifted square labels 501,321,177 have v₃=1, respectively. Those three junctions fail at every parameter.

The remaining two junctions can have any of the four joint pass/fail patterns infinitely often. From 92 to 20 there are seven shortcuts with three odd steps, so the shifted 92 is 92+2^7·3^37 t. Its square label is 9F(t), and the common 20 label is 81G(t), where
```
F(t)=41+A t, A=2^9·3^35
G(t)=1+B t, B=4·3^36.
```
Factors 9 and 81 are squares. Both values are 1 mod4. Their determinant A−41B is 5B/3, with prime divisors only 2,3,5.

- To force both to fail prescribe F(t)≡7 mod49 and G(t)≡11 mod121, using CRT. The exact valuations are one. Example t=10 already gives odd valuations at 7 and 23.
- To force F to fail and G to pass, prescribe F(t)≡7 mod49. The progression for G is reduced, since its values are units at 2,3 and the two roots differ mod7 by the determinant calculation. Infinitely many of its values are primes by Dirichlet. They are 1 mod4 and hence pass. An explicit such pattern is t=4, with v₃₁(F)=1 and G=1+(4·3^18)².
- For F to pass and G to fail, prescribe G(t)≡7 mod49 and use the same reduced-progression argument for F. Here 41 is coprime to 2 and 3.
- For simultaneous success, take a nontrivial positive solution x²−A y²=1, available in infinitely many powers of a Pell unit since A is not a square. Set t=(4y)². Then F=(4x)²+5² and G=1+(8·3^18 y)². This gives infinitely many simultaneous successes with no prime correlation hypothesis.

These are properties of the certified common prefixes. The argument does not require or assert termination after the shifted address 20 for these particular parameter subfamilies.

### Both failures can be combined with a guaranteed terminating tail

This is stronger than merely constructing all four patterns on finite prefixes. Let L=2·3^39 and put h=Lk, so m=20·2^h is a certified landing in the full six-family's congruence class. Its tail reaches 1 by known halvings. For the two junctions,
```
243 F = 10240·2^h−277,
 81 G =    80·2^h+1 .
```
Set k≡1019 mod1265. Direct modular exponentiation gives 10240·2^(1019L)−277 ≡55 mod121 and 80·2^(1019L)+1≡69 mod529. The multiplier 2^(1265L) is 1 in both moduli. Thus F has valuation one at 11, and G valuation one at 23, for the entire terminating subfamily. Combined with the three forced failures, all five junctions fail infinitely often even among settled runs. This does not claim the other three joint patterns can all be forced in a terminating subfamily.

```js
const L=2n*3n**39n;
function pow(x,k,m){let z=1n;for(;k;k>>=1n,x=x*x%m)if(k&1n)z=z*x%m;return z;}
const h=1019n*L;
const a=(10240n*pow(2n,h,121n)-277n)%121n;
const b=(80n*pow(2n,h,529n)+1n)%529n;
if(a!==55n||b!==69n||pow(2n,1265n*L,121n)!==1n||pow(2n,1265n*L,529n)!==1n)throw Error("valuation");
```

## 2. Three unequal square pair sums: local completeness does not produce global completeness

Let Θ(u)=(u³−u)/6, Δ(j)=j(j+1)/2, and B_s=(s³−s)/24 for odd s. Three symmetric pairs with index sums s_i give
    N = Σ B_(s_i) + Σ s_i Δ(j_i).
Choose s_i=a_i² with odd pairwise coprime a_i, all prime factors 1 mod 4. For x_i=2j_i+1 the normalized target is
    Σ (a_i x_i)² = K = 8(N−Σ B_(s_i))+Σ s_i.

**Every modulus is soluble** as a congruence if the offset bound is not imposed. At 2, K≡3 mod8; set two odd coordinates a_i x_i equal to one and take an odd square root of K−2. At an odd prime dividing one a_i, the other two are units, and −1 has a Hensel-lifted square root, so two squares give every residual (use ((K+1)/2)²+((K−1)/(2√(−1)))²=K). At an odd prime dividing none, two squares already cover the field by the size bound (p+1)/2 for the set of squares. If K is zero fix the third square to one before solving for the other two, guaranteeing a nonzero derivative. Hensel and CRT, applied modulo eight times the requested modulus, give the triangular congruence on returning to (x_i−1)/2.

The a_i can be chosen arbitrarily close in relative size to the same large target using disjoint split-prime pairs (5,13), (17,29), (37,41). Powers of one prime give a finite logarithmic mesh modulo the logarithm of the other; the second exponent then rescales to the desired window, and is nonnegative once the scale is large. For instance s_i near 1.5 N^(1/3) also give an interior real solution: setting x_i/s_i equal uses squared proportionality near 4.625/10.125, away from both zero and one.

**Full local coverage still leaves at least two-thirds of the targets when the centers are frozen.** Positivity requires 0≤j_i≤(s_i−5)/2. The tuple count is ∏(s_i−3)/8; the real height width is Σ s_i(s_i−5)(s_i−3)/8. For s_i≥9, s_i(s_i−5)(s_i−3) ≥ (s_i−3)³. Then AM–GM proves that tuple count is **at most exactly one-third of the width**, even before allowing different tuples to collide. For (25,169,289) the base is 1,207,480, width 3,510,699 and tuple bound 130,559. The needed new degree of freedom is moving the centers with N, not enumerating offsets more carefully in one frozen chart.

## 3. Smooth major arcs for the six-tetrahedron equation
For each epsilon>0, all but O_epsilon(X^(2/3+epsilon)) positive integers N≤X are representable by six positive tetrahedral numbers, with the exact fixed mod-eight phase prescriptions in the 16:23 UTC report. This improves that report's 17/18 exponent while using its same local factors and elementary fourth and eighth moments. The claim is an exceptional-set estimate. It gives no bound on a last exception.

Use the prior normalization f(x)=4x³−x, x=8y+c, c∈{−1,0,1}. Thus G_c(y)=(f(8y+c)−f(c))/8=256y³+96c y²+(12c²−1)y. For each target class modulo 8 use the inherited phase pattern, and M=(3N−Σf(c_i))/8. The target is ΣG_c(y)=M. Work in X<N≤2X with P=floor(X^(1/3)). Take a fixed nonnegative smooth function w supported in [1/32,1/8] and positive in [1/20,1/10]. Set S_c(α)=Σ_y w(y/P)e(αG_c(y)). Use Q=P^(1−η), 0<η<1, and define arcs by q≤Q, |α−a/q|≤Q/(qP³) with gcd(a,q)=1. The arcs are disjoint for sufficiently large P, since their pairwise combined widths are below 1/(qq').

On an arc define β=α−a/q and t=βP³. By Poisson summation on each residue class modulo q, the zero-frequency approximation is q^(−1)C_c(q,a)I_c(β), where C is the complete sum and I=∫ w(v/P)e(βG_c(v))dv. The other frequencies have integral
```
P ∫ w(u) e(t G_c(Pu)/P³ − hPu/q) du,    h a nonzero integer.
```
The oscillatory scale is λ=P|h|/q. Since |t|/λ≤Q/(P|h|)≤P^(−η), the derivative after dividing the phase by λ is bounded away from zero, and all higher derivatives of that normalized phase are uniformly bounded on the support of w. Repeated integration by parts bounds this integral by O_A(P(q/(P|h|))^A). Trivially all twisted complete sums have magnitude at most q. Summing h and choosing A large gives arbitrary power saving in the uniform approximation on the full major arcs. The replacement in the product of six sums is thus negligible, using the trivial O(P) bound on each original factor.

For the zero Fourier mode, c is fixed and the support is bounded away from 0, so the derivative of G_c(Pu)/P³ is bounded away from zero uniformly in large P. Hence |I_c(β)|≪_A P(1+|t|)^(−A) by the same integration-by-parts argument. Use the existing major arc arithmetic bound |C_c(q,a)|≪_epsilon q^(1/2+epsilon) for the zero mode, stronger than the trivial bound used on nonzero frequencies. Sum over a by absolute values to get O(q^(−2+epsilon)) for the normalized q-th coefficient. The error extending the t integrals beyond Q/q is bounded by P³ times Σ_(q≤Q) q^(−2+epsilon)(1+Q/q)^(−A), hence O(P³Q^(−1+epsilon)). Extending the series from q≤Q costs the same. The local density lower bound from the previous proof is uniform across admissible M and the eight patterns.

The completed real integral divided by P³ is the convolution at M/P³ of the six pushforwards of w(u)du by G_c(Pu)/P³. This tends uniformly away from the endpoints to the convolution for 256u³, and has a direct uniform lower bound: M/P³ lies near [3/8,3/4], matching six equal real inputs u near 1/16..2^(1/3)/16, strictly inside [1/20,1/10]. Fix the first five variables in uniformly small intervals about that balanced point and solve for the sixth, whose derivative and weight are uniformly bounded below there. Thus the weighted major arc contribution is ≫P³ for every admissible M in the shell.

For the complement, approximate 256α by a/r with r≤P³/Q and |r·256α−a|≪Q/P³ by Dirichlet, taking the denominator cutoff rounded up if needed. If r≤Q/256, the induced rational approximation of α has reduced denominator q≤256r≤Q and meets the arc width Q/(qP³). On minor arcs r≫Q. Classical cubic Weyl gives |S_c|≪P^(1+epsilon) Q^(−1/4), with the 1/P term absorbed since Q≤P. Partial summation transfers Weyl to w. The same bounded variation of the weight and Minkowski transfer the inherited unweighted eighth moment O(P^(5+epsilon)) to the weighted sum. For partial sums of length at most P, the Weyl bound with length replaced by P is valid because each expanded term in the bound is increasing with the length.

In the square of the sixfold product, bound two squared factors pointwise and use Hölder on the other four eighth moments. Bessel then bounds the squared minor coefficients summed over all M by O(P^(9+epsilon)/Q). Failed representations have minor coefficient of magnitude at least a fixed multiple of P³. There are O(P^(3+epsilon)/Q)=O(P^(2+η+epsilon)) such M per residue family. Choose η and the internal epsilon arbitrarily small, and sum dyadic shells. This proves the exponent 2/3+epsilon with the phases preserved. The smaller earlier width Q=P^(1/6) was needed for its sharp-cutoff Riemann-sum error, not for the local algebra. This proof uses a positive smooth weight, so every nonzero weighted coefficient still certifies an ordinary positive-term representation.

Sources [previous local and moment estimates](https://github.com/eliottcassidy2000/math/commit/f420f48b9415fe9d7b0db1f90861359d48985260) · [Poisson summation reference](https://www.math.tau.ac.il/~rudnick/courses/analytic%20number%20theory%202022/functionaleq.pdf) · [Kawada and Wooley on smaller exceptional sets for pure cubes](https://www.math.purdue.edu/~twooley/publ/excsetfinal.pdf). The last source concerns pure cubes, and its stronger estimate is a separate benchmark rather than an input.
