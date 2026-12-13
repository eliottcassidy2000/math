# The fixed low wheel survives full Artin conditioning

Start with the [two-tail cutoff asymptotic](https://github.com/eliottcassidy2000/math/commit/9fb1502555c27efd406ecd8df310460d96282828), [iterated fixed-wheel likelihood law](https://github.com/eliottcassidy2000/math/commit/a7decf4f612e4ee0a4c1bfefe59f5b18da2c419f), and [growing non-Artin tail estimate](https://github.com/eliottcassidy2000/math/commit/dd4aa64740797c02d9f9839f7fb7b24940546d1b). The key distinction is to apply the **full** Artin veto through k first, then read a fixed non-Artin wheel. The following uses the same Hooley splitting-field GRH hypothesis as the cutoff asymptotic; it does not assume that primitive-root primes are uniformly distributed in any other residue classes.

**Theorem.** For every fixed odd squarefree modulus M whose prime factors are non-Artin, the pair of edited offsets (U,V) modulo M on the fully admissible two-tail shape bank converges to independent uniform residues modulo M. Thus the joint local-weight law at *every fixed list of non-Artin primes* is unchanged by screening through the full Artin wheel. This alone is a finite-dimensional result, not a passage from a fixed wheel to the polylogarithmic threshold in the tail estimate.

## 1. Infinite-wheel survivors in fixed non-Artin classes

Let f indicate odd positive integers with no Artin prime factor, and S(x)=sum_{n≤x}f(n)~C x/(log x)^δ as in the cutoff proof. For nonprincipal χ modulo any fixed divisor D of M, apply [Halász's theorem](https://arxiv.org/abs/1706.03749) to fχ. Uniformly for |t|≤(log x)^A with A fixed, the Euler product gives an elementary comparison
```
sum_(p≤x) Re(f(p)χ(p)p^(−it))/p
 ≤ log|L(1+1/log x+it,χ)| + sum_(p≤x, Artin) 1/p + O(1).
```
Indeed deleting a prime can increase the real sum by at most 1/p; smoothing changes it by O(1), and higher powers and p=2 contribute O(1). For fixed nonprincipal χ, split the Dirichlet series at a constant times |t|+2. The harmonic initial sum and the bounded partial sums in the tail give |L|≪_D log(|t|+3). Hooley and partial summation give the Artin reciprocal sum δ log log x+O(1). Thus the Halász distance is at least (1−δ)log log x−O_D(log log log x). Taking a sufficiently large fixed A in Halász gives sum f(n)χ(n) ≪ x/(log x)^(1−δ)+o_in_exponent, where the notation means x/(log x)^(1−δ−o(1)). Since δ<1/2 this is o(S(x)). Only the global Artin prime density entered.

For a residue r modulo M, put d=gcd(r,M), D=M/d. Write n=d m and use the unit class m≡r/d mod D. All prime divisors of M are allowed, hence f(dm)=f(m). Finite inclusion–exclusion removes primes of D from the principal term at cost ∏_(p|D)(1−1/p); nonprincipal character contributions are negligible. The resulting leading fraction is (1/d)∏_(p|D)(1−1/p)/φ(D)=1/M. This also includes r=0 and does not discard nonunit residue marks.

## 2. Pass to the actual cutoff and to the shape window

Use the existing decomposition of the quadratic terminal offset: infinite-wheel survivors, plus a single Artin factor q>k, plus the negligible two-factor error. For each q>k invert q modulo fixed M and apply Step 1 to the cofactor in the corresponding residue. For q≤x^(1−η) this is uniform over the finite set of residues and the cofactors tend uniformly to infinity. The omitted q>x^(1−η) contribution is bounded by its *unrestricted* count from the cutoff proof, with relative error tending to zero as η tends to zero. Hence the actual finite-wheel count B_k(x) has asymptotic fraction 1/M in every residue, uniformly on fixed quadratic-scale intervals.

The linear offset a=2u−1 passes through k if it is an infinite-wheel survivor, apart from the lower-order large Artin prime exceptions already counted in the cutoff proof. Thus for any fixed residue on a, its weighted u-sum (weight u²) has fraction 1/M by partial summation. For each u at macroscopic scale the conditional quadratic interval has fraction 1/M in any fixed residue of b=4u−1+2v by the previous paragraph. Small u and the edge wheel at k+1 are lower order as before. The affine determinant is a power of two, so (a,b) and (U,V) induce equivalent bijections modulo M. This proves the joint law after the full conditioning, not just after finitely many vetoes.

To deduce the full limiting relative likelihood it remains to control the band between fixed M and a growing low threshold. Neither the character estimate as stated (fixed modulus) nor the already controlled upper tail supplies that interchange automatically.
