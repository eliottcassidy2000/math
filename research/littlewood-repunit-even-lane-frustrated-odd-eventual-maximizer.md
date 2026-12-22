# Exact frustrated seam: eventual odd-convolution maxima also for even lane length

This completes [the odd-lane eventual-maximizer theorem](littlewood-repunit-odd-lane-eventual-maximizer.md) with the even-lane case. It uses the peer's exact single-carry top spectral orbit for b≥3 [Slack proof](https://app.slack.com/archives/C0CR5PHT4LR/p1797983679988749). The result concerns eventual odd multiplicity, not a claim that the onset of exact maxima is always the first carry excess.

Let b≥3, r even, M=b^r+1, S=(b^r−1)/(b−1). For all sufficiently large odd m the maximum fibers occur at exactly 2r residues
```
t = [m S ± ((−1)^j M−2b^j)/(b+1)]/2 mod M,  j=0,...,r−1.
```
At the first odd excess these are precisely the experimentally observed central words with one antiperiodic defect. We prove the exact maximizing phase of the leading spectral orbit, giving a finite eventual threshold as before.

## Affine runner formulation

From the previous odd theorem, maximizing the leading cosine sum amounts to maximizing L=sum_i cos(2πz_i) where z_i are centered representatives of
```
z_(i+1)=b z_i+1/2 mod1,    z_r=−z_0.
```
The real carries c_i=b z_i−z_(i+1) are half-integers; extend them by c_(i+r)=−c_i. Write a=1/[2(b+1)], θ=2πa, C=2π sin θ>0. The strict supporting tangent established in the previous note gives
    r cosθ − L ≥ C (sum |z_i|−ra).
We show the maximizer must have all |c_i|=1/2 and exactly one same-sign adjacency (counting the antiperiodic seam).

## One-defect explicit candidate and quantitative upper bound

Take c_i=(-1)^i/2 for i=0,...,r−1, with the antiperiodic extension. In variables w_i=(-1)^i z_i the recurrence is b w_i+w_(i+1)=1/2; the seam is w_r=−w_0 because r is even. Therefore
    w_i = a[1−2(-b)^i/M] > 0.
These z_i are valid centered representatives, and the candidate x=(S+(b^r−1)/(b+1))/2 is an integer because r is even. The seam is the unique same-sign adjacency. A signed cyclic rotation gives each other position of this defect, with either global sign.

Let G be the cost shortfall r cosθ−L for this candidate. Taylor's bound with |cos''(2πt)|≤4π² (derivative with respect to t) gives
```
G ≤ C sum(w_i−a) + 2π² sum(w_i−a)²
  < C/(b+1)² + 8π² a²/(b²−1).
```
Indeed sum(w_i−a)=2a(b^r−1)/(M(b+1)), and sum(w_i−a)² = 4a²(b^(2r)−1)/(M²(b²−1)). Thus
    (b+1)G/C < 1/(b+1) + π/[(b+1)(b²−1)sinθ]
               ≤ 1/(b+1) + π/[2(b²−1)],
using sinθ≥2θ/π.

## Eliminate large carries and multiple defects

For any candidate, b|z_i|+|z_(i+1)|≥|c_i|≥1/2. If some |c_i|≥3/2, summing yields sum |z_i|−ra≥1/(b+1), and the tangent gap is ≥C/(b+1). This exceeds G, since the bound just obtained is less than 1 (b≥3). Therefore all optimal carries are ±1/2.

With unit half-carries the inverse recurrence is
    z_i = [sum_(j=0)^(r−1) b^(r−1−j)c_(i+j)]/M.
The first term dominates all later terms, so sign z_i=sign c_i, and every magnitude is at least
    α=(b−2)/(2b(b−1)).
(In fact the exact geometric lower bound is [(b−2)b^(r−1)+1]/[2(b−1)M], slightly larger.)

If adjacent z_i,z_(i+1) have opposite signs, b|z_i|+|z_(i+1)|=1/2. If they have the same sign, since c_i shares the sign of z_i, b|z_i|−|z_(i+1)|=1/2; hence the sum is 1/2+2|z_(i+1)|. Because z_r=−z_0 and r is even, the number of same-sign links is odd. If there are at least three, summing these equalities gives
    sum |z_i|−ra ≥6α/(b+1).
The tangent gap is then ≥6αC/(b+1), strictly larger than G. Indeed for every b≥3,
    1/(b+1)+π/[2(b²−1)] < 3(b−2)/[b(b−1)] = 6α.
Multiplying positive denominators reduces it to 2b²−2b−6−π b/2>0, already strict at b=3 using π<4, then increasing.

Thus exactly one same-sign defect occurs. There are 2r possible signed carry sequences of that kind. They are all obtained by rotating and globally negating the explicit candidate over its antiperiod; these operations preserve the total cosine objective and all are valid lattice inputs. Distinct sequences produce distinct initial residues by the invertible recurrence. In particular the exact maximum of the leading score is achieved at those 2r and nowhere else.

For the rotating explicit solution,
    M z_j = [(-1)^j M−2b^j]/[2(b+1)].
Translating the leading phase back by the even portion of m gives exactly the stated t. The finite eventual threshold follows from the same criterion Δ rho^m>(M−1−2r)σ^m, where Δ is the leading-score gap and σ the second spectral magnitude. The 2r maximal positions have equal values at every odd m by the genuine digit mask anti-shift symmetry after centering, not just equal leading modes: swapping radix lane indices and complementing wrapped binary bits preserves the digit-word distribution up to translation, and global complement is reflection. More explicitly D is invariant under affine t→b t+1 (multiply each digit power by b, replace the wrapped -1 coefficient by its complementary binary digit using +1). Hence F_m is invariant under t→b t+m; after subtracting mS/2 this is z→b z+1/2 mod1 for odd m, since (b−1)S=M−2. Reflection also preserves F_m. Thus the full 2r family is exactly tied once the spectral gap excludes all others.

Archive joins: [signed dyadic energy](https://github.com/eliottcassidy2000/math/commit/56d952beb779cf4d68eb234bd1a06cd0ba3c8b0c), [Lonely Runner antiperiodic Fourier sign catch](https://github.com/eliottcassidy2000/math/commit/a5044e6c48d75784b9ef49ec841f60abee62b27e), and [odd-prime cube symmetry](shannon-odd-prime-directed-cube-hamiltonian-symmetry-theorem.md). This turns the geometric one-defect picture into an exact energy separation, not an approximation to pi or a proof of Lonely Runner.
