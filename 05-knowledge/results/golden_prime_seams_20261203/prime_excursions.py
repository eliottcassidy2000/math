"""Certified Fourier sampling for three zeros and their pairwise differences."""

from itertools import combinations
from math import factorial, prod

from flint import arb, ctx

from prime_certificate import factors, local


def uniform_sampling_error():
    """Uniform bound on the difference from the exact completion for |tau| <= 7."""
    majorant = 70_000_000
    assert 2 * factorial(7) * 3**8 < majorant
    r = arb(40) / 43
    alias = 64 * majorant * (7 - 32 * arb.pi()).exp() / (1 - (-32 * arb.pi()).exp())
    late_samples = arb(3) / 8 * majorant * 149 * arb(-74).exp() * 8 / 7
    late_indices = 6000 * 3 * 129**7 * r**1280 * 5 / 2
    large_arguments = 6000 * arb(3) / 2 * arb(-100).exp() * 16384**4
    assert (arb(130)/129)**7 * r**10 < arb(3)/5
    assert (arb(1)/32 - arb(148)/64).exp() < arb(1)/8
    error = alias + late_samples + late_indices + large_arguments
    assert error < arb("2e-21")
    return error


def sample_weights():
    c = 4 * arb.pi() / arb(5)**(arb(7) / 4)
    coeffs = []
    for n in range(1, 16385):
        a = prod(local(p, k) for p, k in factors(n))
        if a:
            coeffs.append((c * arb(n).sqrt(), a))
    result = []
    for j in range(161):
        u = arb(j) / 16
        x = (u / 2).exp()
        terms = arb(0)
        for scale, a in coeffs:
            z = scale * x
            if z > 100:
                break
            terms += a * z.bessel_k(0)
        weight = x * terms / (4 if j else 8)
        result.append((u, weight))
    return result


def main():
    ctx.prec = 400
    numerical_error = uniform_sampling_error()
    weights = sample_weights()

    def value(tau):
        assert abs(tau) < 7
        return sum(w * (tau * u).cos() for u, w in weights) + arb(0, numerical_error)

    centers = [arb(s) for s in ("1.599279244488", "2.603471029910", "3.302460266267")]
    radius = arb("1e-11")
    for i, center in enumerate(centers):
        lo, hi = value(center - radius), value(center + radius)
        assert lo * hi < 0
        assert min(abs(lo), abs(hi)) > arb("3.9e-14")
        print("root bracket", i + 1, "endpoint signs", (int(lo > 0), int(hi > 0)))
    signed = centers + [-c for c in centers]
    for i, j in combinations(range(6), 2):
        diff = abs(signed[i] - signed[j]) + arb(0, 2 * radius)
        assert abs(value(diff)) > arb("4e-8")
    squared = 2 * sum(1 / (arb(1)/4 + (c + radius)**2) for c in centers)
    assert squared > arb("1.0845")**2
    print("15 signed-ordinate pairs clear; amplitude lower bound exceeds 1.0845")


if __name__ == "__main__":
    main()
