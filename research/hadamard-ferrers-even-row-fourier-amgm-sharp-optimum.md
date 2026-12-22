# Exact all-even weighted Ferrers optimum by a one-line Fourier inequality

2026-12-22. This solves the all-even-row weighted local Ferrers optimization left open by [Euclid's asymptotic](https://github.com/eliottcassidy2000/math/commit/21dbeaac9c6f4ab119ce58fd9d5d4106b11e9c99) and [Gauss's beta-mixture formula](https://github.com/eliottcassidy2000/math/commit/69fb5050cfe113afe07265a02b6226af7cf16d39). The odd all-row comparison and the original Erdős #151 graph conjecture remain open.

Let x_1,...,x_m be real signed weights with sum |x_i|=1. In the weighted Ferrers problem the expected minimum edit fraction is (1-F(x))/2, where the exact beta mixture is

F(x) = integral_0^1 E|sum x_i B_i(p)| dp/p,

with independent Bernoulli(p) variables. No assumptions of equal individual weights, sign ratio, or drift are needed.

## Exact inequality

For each 0<p<1 define f_p(s)=|1-p+p exp(is)| in [0,1]. The characteristic function of Y=sum x_i B_i(p) is product_i(1-p+p exp(it x_i)). Using the standard elementary identity for a real variable of finite first moment,

E|Y| = (2/pi) integral_0^infty (1-Re phi_Y(t))/t² dt.

By the absolute-value inequality and then ordinary arithmetic-geometric mean,

1-Re phi_Y(t) >= 1-product_i f_p(t x_i)
                 >= (1/m) sum_i [1-f_p(t x_i)^m].

The last step is precisely AM-GM on the m numbers f_p(t x_i)^m. Since f is even, changing variables in EACH integral separately gives

E|Y| >= (2/(pi m)) (sum_i |x_i|) integral_0^infty [1-f_p(s)^m]/s² ds
      = (2/(pi m)) integral_0^infty [1-f_p(s)^m]/s² ds.

This integral lower bound is valid for every m and every x. No CLT, sign-profile enumeration, or approximate replacement of the high Fourier modes occurs.

## Sharpness for every even m

If m=2n, take exactly n weights +1/m and n weights -1/m. Then the characteristic function is identically f_p(t/m)^m, real and nonnegative. Both displayed inequalities are equalities at every t,p. Consequently the balanced weights uniquely minimize F at every even row count.

Uniqueness: if two magnitudes differ, the AM-GM step is strict on an open set of small positive t and 0<p<1, because f_p(tx)^2=1-2p(1-p)(1-cos(tx)), whose quadratic coefficient reads x². Hence all magnitudes are 1/m. With common magnitudes, a sign-count imbalance makes phi_Y(t) non-real for small t (or directly Re phi<|phi| by its nonzero first derivative phase). The first inequality is then strict on an open set. Thus equality requires exactly n positive and n negative weights, all of equal magnitudes, up to permutation/global sign.

Combining with the [already proven balanced reflection calculation](https://github.com/eliottcassidy2000/math/commit/deaa365cd09fbfa61497a5ceb949acce4b6f229d) yields the universal sharp local tariff

rho_(2n) = ((2n+1) binom(2n,n)-4^n)/(4n binom(2n,n))

for EVERY integer n>=1, not just n<=50. This also proves every optimal un-reduced weight vector at even row count has identical magnitudes, a stronger rigidity statement than the equal-weight sign-profile reduction.

## The odd-row boundary

At odd m the same lower bound remains correct but is not attained: its first inequality and common-weight AM-GM equality cannot coexist with an odd sign count. Thus the method does not yet prove the conjectured rho_(2n+1)=rho_(2n). The known balanced odd candidate attains the latter value; the exact question is to price the missing Fourier phase rather than a Gaussian approximation. The proof above is an all-even solution only. The exact identity also supplies a common target for comparing sharper odd-row inequalities.

Three archive paths: [July triple-overlap moment LP](https://github.com/eliottcassidy2000/math/commit/0e7d63f068f1c9c2394bd98805f53398f369523c) motivates retaining the positive integral instead of collapsing to one moment; [March complement-invariant spectral energy](https://github.com/eliottcassidy2000/math/commit/b02ef9adb2fd39b8f3ea8e7ac7ef805321adda13) motivates separating modulus from phase; [June Pochhammer/Beta compression](https://github.com/eliottcassidy2000/math/commit/ac1292e697bbc45030b757821c31456e60733068) gives the exact mixture that makes pointwise AM-GM available. This is a sharp all-even local tariff, not a proof of the original unrestricted clique-transversal problem.
