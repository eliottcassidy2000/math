# The -5/-7 duration isometry has an exact flat Fourier band

The physical 101 entrance map of the -5/-7 highway, as normalized in the two-coordinate duration study, is
```
F(m)=(-2*9^(-m)-14)/16=-(9^(-m)+7)/8
```
on Z_2. It is an isometry by LTE: v_2(F(m+h)-F(m))=v_2(h). This is stronger than a bijection; its curvature also has an exactly flat finite Fourier spectrum on a named coset. In particular it is not statistically interchangeable with a collection of fresh time columns in the [reflected-word Poisson law](https://github.com/eliottcassidy2000/math/commit/582921881bd07dbfa7c602394f3c2a8999d7f4ae).

Let q=2^k, e_q(z)=exp(2πiz/q), S_k(a,b)=sum_(m mod q) e_q(am+b F(m)). For every k>=4 and odd b,
```
|S_k(a,b)|² = 2^(k+3) if a+5b=0 mod8,
                0       otherwise.
```
For arbitrary b≠0, put e=v_2(b)<k. The sum is zero unless 2^e divides a, and otherwise is 2^e times the corresponding lower-modulus sum with frequency pair (a/2^e,b/2^e), k replaced by k-e. Through k<=3 the map is precisely affine F(m)=m-1 mod2^k. These formulas determine the *entire absolute spectrum*, including its zero frequencies.

Consequently the maximum rectangular discrepancy of the physical graph over intervals I,J modulo q obeys
```
sqrt(q) << max_(I,J) |#{m in I : F(m) in J}-|I||J|/q| << sqrt(q)(log q)^2.
```
The exponent 1/2 is sharp. Arbitrary interval lengths and origins are allowed. This is also a genuine refinement for the fixed physical exponent/entrance rectangle count when both normalized free coordinates are long; it does not turn a deterministic duration scan into independent trials.

## 1. Exact autocorrelation

For h modulo q,
```
F(m+h)-F(m)=-9^(-m)*(9^(-h)-1)/8.
```
The coefficient multiplying 9^(-m) has valuation v_2(h). As m ranges modulo q, the powers 9^(-m) run uniformly over 1+8 Z modulo q, each with multiplicity 8. For odd b, the inner autocorrelation
```
A(h)=sum_m e_q(b(F(m+h)-F(m)))
```
therefore vanishes unless 2^(k-3)|h. On those eight strides the inner phase is constant modulo q. To calculate it, use the 2-adic logarithm c=log(9)/8, an odd integer of residue 5 mod8 (series starts 1-4, subsequent terms divisible by 8). Expanding 9^(-h)=exp(-h log9) gives
```
-(9^(-h)-1)/8 = c h mod2^k,
```
since the second term has valuation at least 2v_2(h)+2>=2k-4>=k; later terms have larger valuation. Multiplication by 9^(-m)=1 mod8 changes no phase on these h. Thus
```
|S_k(a,b)|²=sum_h e_q(ah)A(h)
           =q sum_(j=0)^7 e_8((a+bc)j)
```
and character orthogonality gives the assertion. If b even, split m into its class modulo 2^(k-e) and its 2^e lifts. Because F is an isometry, the bF phase is constant across lifts; summing the a phase gives the stated cancellation or reduction. For the small affine layers use (9^(-m)-1)/8=(9^(-1)-1)m/8 mod8 by the binomial theorem, giving F(m)=m/9-1=m-1 mod8.

## 2. Prefix rescaling: the band moves to its actual depth

For a fixed exponent prefix m0 mod2^t, normalize the variable coordinate by
```
F_t(x)=[F(m0+2^t x)-F(m0)]/2^t
       =-9^(-m0)(g^x-1)/2^s,   g=9^(-2^t), s=t+3.
```
Here v_2(g-1)=s, and c_t=9^(-m0)c is the derivative at zero. As before, v_2(F_t(x+h)-F_t(x))=v_2(h). The same autocorrelation proof now yields, for k>=s+1 and b odd,
```
|sum_x e_q(ax+bF_t(x))|²=2^(k+s)  if a+b c_t=0 mod2^s,
                         0         otherwise.
```
The powers of g traverse 1+2^s Z, the permitted strides have valuation >=k-s, and the quadratic remainder valuation is >=2(k-s)+s-1>=k. For k<=s, F_t is exactly affine with slope F_t(1) by the binomial theorem. The transition at k=s+1 is genuinely nonaffine: the odd-b spectrum has two nonzero positions. Arbitrary even b reduces by its valuation as before. Thus the fixed prefix changes *where* the flat band starts; it does not alter its algebraic shape.

## 3. Interval rectangle discrepancy

With unnormalized coefficients hat(1_I)(a)=sum_(x in I)e_q(-ax), Fourier expansion gives the rectangle discrepancy as a sum of nonzero frequency pairs divided by q². Both marginals of F are uniform, so terms a=0 or b=0 vanish unless both zero, which is the main term. Moreover the spectrum above implies v_2(a)=v_2(b)=e for every nonzero pair with nonzero contribution (also in the reduced affine cases, because slopes are units).

Set q'=q/2^e. For any interval and a≠0 with exactly that valuation, geometric summation gives
```
|hat(1_I)(2^e a')| <= min(|I|, O(q'/min(a',q'-a'))).
```
Summing over all nonzero a' gives O(q' log(2q')), irrespective of the interval origin, and likewise for J. The spectrum gives |S(a,b)|<=sqrt(2^s q 2^e) in both true flat and affine reduced cases. Therefore the absolute discrepancy is bounded by
```
q^(-2) sum_(e>=0) sqrt(2^s q 2^e) * O((q/2^e)^2 log²(2q/2^e))
  << sqrt(2^s q) log²(2q).
```
For the original graph s=3 is fixed. For a normalized prefix rectangle the factor 2^(s/2) tracks its physical extra precision. The elementary single-class count of a fixed duration scan remains useful for short sides, so take the minimum of the applicable literal-class bound and the spectral bound.

To lower-bound the unrestricted discrepancy, select (a,b)=(3,1) for the original graph. It is a nonzero frequency in the support and |S(3,1)|=sqrt(8q). Let D(i,j)=sum_{x<i,y<j} μ(x,y), where μ(x,y)=1[y=F(x)]-1/q. Both boundary marginals vanish. Double discrete summation by parts writes S as a weighted sum of D(i,j) times adjacent differences of the two exponential characters. The total absolute product of those differences is at most (2π*3)(2π*1)=12π². Thus max|D(i,j)|>=sqrt(8q)/(12π²), proving square-root order up to logs even for initial rectangles only. For each fixed t,m0 one can use a fixed small representative of -c_t mod2^s and b=1 for the same exponent with a different constant; no uniform lower constant in t is claimed.

## 4. A joint additive-moment read

The exact graph spectrum agrees with the direct mixed-difference valuation: a j-fold difference with strides h_i has valuation
```
3(j-1)+sum_i v_2(h_i)
```
for the original graph (s(j-1) for the prefix-normalized map). This follows by factoring the j binomial differences 9^(-h_i)-1. Thus the fraction of j-dimensional additive parallelepipeds preserved as such modulo 2^k, with uniform independent strides, is
```
2^(-(H+j-1)) sum_(i=0)^(j-1) binom(H+j-1,i),
H=max(0,k-3(j-1)),
```
and H=0 gives one. For j=2 the formula is (H+2)/2^(H+1). The finite cube-law interpretation is the negative-binomial valuation tail: v_2 of an untruncated Haar integer counts failures before its first fair success, and only valuations up to H<=k matter. Hence the finite modular count equals the infinite geometric-tail calculation exactly. This further distinguishes additive rectangles from independently refreshed input bits.

## Exact controls

All strides through k=10, t=0,...,5, m0=0,1,5 were replayed by constructing the graph mod2^k with exact integer modular powers at precision k+s. If k<=s checked every value against the affine graph (2,988 values). For k>s, for each h count the exact multiset of differences F_t(x+h)-F_t(x) modulo q: 33,840 stride cases. In the 4,392 eligible strides the entire multiset was the singleton residue c_t h. In the remaining 29,448 cases the two antipodal exponent counts at every pair z,z+q/2 were equal, certifying cancellation for every odd character. No floating-point Fourier assertion is needed for these checks.

## Archive transfers

- [Golden conductor split](https://github.com/eliottcassidy2000/math/commit/56fcfe2b97e835e3191830498b74c4c31c7ba185): precise order containment rules out a complete set of local phases. Here relative 2-adic depth selects a literal coset of Fourier modes.
- [Uniform near-fair Poisson extremes](https://github.com/eliottcassidy2000/math/commit/582921881bd07dbfa7c602394f3c2a8999d7f4ae): the Poisson model samples fresh words; the present duration graph is deterministic with nontrivial additive curvature.
- [Conductor-complete GRH character decoder](https://github.com/eliottcassidy2000/math/commit/fd9b376048a83bd673419ffd535e0a1ad1fbcec8): a symmetric physical endpoint mark restores the full conductor read. The flat Fourier band is a finite 2-adic example of exactly which additive characters survive, not a statement about Dirichlet zeros.
- [Gaussian square carry](https://github.com/eliottcassidy2000/math/commit/aa7e54ae74689b2db2ae409190d9c34fd993a7c2): a hidden carry state changes the literal physical overlap, even at the same radix.

The arithmetic graph law does not assert the distribution of actual Collatz macro encounters, prove pointwise descent, or decide a general orbit's freshness.
