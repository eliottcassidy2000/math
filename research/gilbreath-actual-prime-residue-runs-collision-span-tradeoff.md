# Collision concentration or short length for actual Gilbreath residue runs

Use [the actual-prime hot-window charge](https://github.com/eliottcassidy2000/math/blob/a94474c84204e807a0088d885ecd8cb0cccab72e/research/littlewood-gilbreath-isolated-gap-pascal-run-cap.md) without requiring monotonicity, a hot consecutive subblock, or bounded repetition of every particular value. The surviving assumption is explicit: a long residue run must have many collisions of *exact integer outputs*. The collision count comes from the distinction between a total and its fiber-size distribution in the frieze discussion. It is not a claim that actual primes have a prescribed collision law.

Let R consecutive entries in depth d of the nonnegative absolute half-gap difference table be supported by consecutive primes in [X,2X]. Put q=d+1. Suppose every one of the R entries has the same residue modulo m≥1; m=1 imposes no condition. Write f_v for exact output multiplicities and put B=Σ_v f_v²/R. Thus B≥1 is the mean multiplicity of the value seen by a uniformly random entry. Let S be the span of the complete input prime block. If R≥8B then

    S ≥ m R²/(8 B q).

Proof: among the allowed nonnegative values in the residue class, let T=floor(R/(4B)); the first T possible values contain at most √(TΣ f_v²)≤R/2 entries by Cauchy–Schwarz. All other entries are at least mT≥mR/(8B). Each is supported by some raw half-gap at least that large, since a nonnegative absolute difference is at most its largest parent. Each input gap lies in at most q windows. So at least R/(2q) distinct raw half-gaps have that size. Restoring the factor two from half-gaps proves the bound. No independence assumption occurs, and the high outputs need not be consecutive.

Let h be a uniform short-interval density scale, meaning every interval in [X,2X] of length comparable to h can provide ≫h/log X primes by disjoint blocks; it suffices to have this for the intervals [x,x+x^0.525] from [Baker–Harman–Pintz, p. 562](https://www.cs.umd.edu/~gasarch/BLOGPAPERS/BakerHarmanPintz.pdf#page=31), taking h a constant multiple of X^0.525. Pack these intervals into the support interval; its prime count is exactly R+q. Thus S≪h+(R+q)log X. If q log X≤h, solving the two bounds (and allowing R<8B) gives

    R ≪ B(1 + q log X/m) + sqrt(B q h/m).

The estimate is uniform in m, d and R in the stated range, with constants coming only from the short-interval density lower bound. In particular for bounded B and fixed depth the m=1 case gives the same X^(21/80) scale as the strictly drifting bound, but it applies to arbitrary permutations and irregular revisits of exact values. Larger moduli improve the bound for a diffuse same-residue run. A fully constant run has B=R, so the argument does not restrict it. It supplies no upper bound on B for actual parity or odd-prime runs, no Cramér-scale maximum-gap result, and no apex proof.

Equivalently, a long residue run requires a measurable excess of collisions. This sets a target for marked prime experiments: keep the exact post-fold value histogram as well as the residue color, so the diffuse and concentrated regimes can be tested separately.
