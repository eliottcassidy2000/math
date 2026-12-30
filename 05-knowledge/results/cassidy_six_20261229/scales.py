"""Exact margins in the three sample-site regimes, using partner index sums 2b-2 and 2b-3."""
from fractions import Fraction as Q
data = [
    ("0.998", "1.030", "0.0310", "3.600", "0.063"),
    ("1.030", "1.048", "0.0482", "3.798", "0.097"),
    ("1.048", "1.050", "0.0502", "3.830", "0.101"),
]
S = Q(21, 20)
for row in data:
    lo, hi, alpha, B, f = map(Q, row)
    # For a >= 2 and b=ceil((2a+2S-B)/1.5), h=(2a+2S-B)/(2b).
    length = 4 + 2*S - B
    h_min = Q(3,4)*length/(length+Q(3,2))
    h_max = Q(3,4)
    assert h_min > 6*alpha
    assert f < B-S
    # The two powers of F^{-1/2}, the intermediate range and the fourth derivative.
    derivative_margin = min(f/2-alpha, (4*lo-B+S)/14-alpha,
                            (B-3*h_max-hi)/2-2*alpha,
                            (5*lo-B)/14-2*alpha, lo/8-2*alpha)
    assert derivative_margin > 0
    mass_margin = B/2-S-f-5*alpha-Q(1,2)
    assert mass_margin > 0
    kernel_margin = (1-hi+alpha)/2
    assert kernel_margin > 0
    print(f'{lo} through {hi}: derivative margin {derivative_margin}, '
          f'mass margin {mass_margin}, kernel margin {kernel_margin}')

    assert mass_margin >= Q(11,1000)
    assert kernel_margin >= Q(1,10000)
    assert h_min >= Q(36,100)
    assert (B-3*h_max-S)/2 > 2*alpha
    assert lo/8 > 2*alpha
p = 2 + 4*S
assert p == Q(31,5)
assert Q(16,56) + (p-2)*Q(57,140) < 2
assert 2 + (2+Q(2,100))*Q(30,13) == Q(433,65)
assert Q(3,130)/(Q(433,65)-p) == Q(1,20)
print("moment",p,"remainder exponent at 41/40",(160-p)/80)
