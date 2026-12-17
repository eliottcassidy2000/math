# Beyond read-two: six is the sharp rank-two uniform Gaussian threshold

[Hadamard's pooled read-two law](https://github.com/eliottcassidy2000/abstract-structures/blob/6b9f2c876aeb50969b9ca020a4fd0d18d69a2364/research/twin-pooled-read-two-component-parity-law.md) reduces components to single parity laws. A single parity law of length ≥5 is variance-sharp. Two independent, overlapping constraints are different: length five no longer suffices.

## The theorem

Let Y_i be sign characters of independent fair bits, multiplied by arbitrary fixed signs. Let C⊂F₂^n be their dependency code: c∈C if the unfixed product over the indicated rows is 1. For each row put

    charge_i = sum_(0≠c in C, i in supp(c)) 1/|supp(c)|.

If all nonzero words have weight ≥6 and charge_i≤1/3 for every i, then for arbitrary real w,

    E exp(t sum_i w_i Y_i) ≤ exp(t² sum_i w_i²/2).

In particular this holds for every dependency code of dimension two and minimum weight ≥6: a participating row lies in exactly two of its three nonzero supports. It also holds for rank r≥2 with minimum weight ≥3·2^(r−1). The variance proxy is sharp, since there are no dependencies of weights one or two.

There is a rank-two linear sign model of minimum dependency weight five whose Gaussian bound fails, even with every weight equal. It is realizable in an abstract read-three incidence bank. Thus six is the smallest **uniform rank-two minimum-weight threshold**, not a characterization of every individual weight-five case.

## Positive Fourier expansion and the charge bound

Write z_i=|tanh(t w_i)|. Expansion in sign characters gives the exponential moment as the independent product of coshes times a signed sum indexed by C. Bound this last sum by 1+sum_(0≠c) prod_(i in supp(c)) z_i. Its log is at most the sum without 1. For each nonzero support of length l, AM–GM and l≥6 give

    prod z_i ≤ (sum z_i^l)/l ≤ (sum z_i^6)/l.

Summing charges makes this at most (1/3)sum z_i^6. This is paid for by the cosh slack D(z)=(atanh z)^2/2+log(1-z²)/2, since D(z)≥z^6/3.

Here is a rational certificate for that last scalar inequality. With s=z²,

    D(z) = sum_(j≥2) [ (sum_(k=1)^(j−1) 1/(2k+1))/(2j) ] s^j.

It follows by differentiating, since D'(z)=(atanh(z)−z)/(1−z²). Truncate 3D/s² at j=10 to get the convex polynomial A(s). The tangent to A at s=519/1000 is everywhere below A. Its excess over s at the endpoints 0 and 1 is respectively

    247913107757118654346611293977 / 226326100000000000000000000000000,
    388919222547214656394129825931 / 678978300000000000000000000000000.

Both exceed 1/2000, proving the inequality on [0,1). This exact certificate needs no numerical optimization.

## A positive effective parity counterexample

Use groups A,B,C of sizes 2,3,3 and impose even sign-product on A∪B and A∪C. The third nonzero support is B∪C. Their lengths are 5,5,6. Equivalently generate the image using tree-edge columns within each group plus one column with one entry in each group. The latter has read three, the others read two, and together they span precisely the common kernel of the two desired parity checks.

At equal tilt x=log 2 the log of the moment is

    8 log(5/4) + log(1 + 2(3/5)^5 + (3/5)^6).

It exceeds 8·(7/32)+9/50=1.93: use log(1+u)≥u−u²/2, and note the second u is >1/5 and <1. Meanwhile the claimed Gaussian exponent 4(log 2)^2 is <4(347/500)^2=1.926544. The latter bound follows from the convergent series log 2=2 atanh(1/3), retaining its first two terms and bounding the rest geometrically using 2k+1≥5. Hence a cutoff that supplies only four-wise independence cannot extend the read-two conclusion. Deleting any one row of this particular bank restores the sharp proxy: in the surviving bank the only remaining dependency is a single length-five or length-six support. This uses the [single-block bound](https://github.com/eliottcassidy2000/math/blob/b5bbaec9e3cd26ae643b0e1870dcad40d0177491/research/twin-chowla-two-live-prime-cycle-girth-sharp-gaussian.md).

This result prices general live-prime incidence once its dependency code is known. The counterexample is an abstract incidence example, **not** an asserted arithmetic realization inside a Chowla bank, and the theorem does not estimate fixed Liouville signs.

## Three archive links

- [Oriented dyadic exterior faces](https://github.com/eliottcassidy2000/math/blob/36b30433dd8e0c71b0212da09e0800bc4f132308/research/tournament-exterior-face-orientation-dyadic-invariant-defect.md): physical faces and independent bad orbits have different counts. Here use incidence of each physical row in true codewords; graph degree or number of live primes is not a substitute.
- [Named Pascal-cycle counts](https://github.com/eliottcassidy2000/math/blob/8283b5b8740a4d23652826fcbd514a77ad3b66c9/research/gilbreath-cycle-count-certificate-null-law.md): a sum over independent components is simpler than a shared fault mask. Our overlapping-check example has no short dependency but shares enough row charges to break the independent proxy.
- [Append-only tournament score pairing](https://github.com/eliottcassidy2000/math/blob/c7edc2279185e6395c508ab9a82200f84a739b08/research/grh-marked-append-only-exact-parallel-arrival-budget.md) pays by the worst marked load, rather than overall sum. The coordinate charge similarly uses the worst physical row.
