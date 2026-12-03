"""Lift a certified contiguous residual interval by a single figurate summand."""
from math import comb


def octa(i):
    return i*(2*i*i+1)//3


def tetra(i):
    return comb(i+2,3)


def lift(shape, bound, hole_cap):
    lo, hi = 0, 1
    while shape(hi)-shape(hi-1) <= bound-hole_cap:
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if shape(mid)-shape(mid-1) <= bound-hole_cap:
            lo = mid
        else:
            hi = mid
    return lo, shape(lo)+bound


if __name__ == '__main__':
    endpoint = 1_200_000_000_000
    expected = [309_815_065_268_908_176, 40_645_975_469_211_268_222_979_695,
                61_078_740_584_301_471_607_393_545_586_439_071_551]
    for k,(cap,want) in enumerate(zip([65_285_683,11579,309],expected),5):
        anchor,endpoint = lift(octa,endpoint,cap)
        assert endpoint == want
        print(f'{k} octahedral, index {anchor:,}, endpoint {endpoint:,}')
    anchor,endpoint = lift(tetra,280_000_000_000,343867)
    assert endpoint == 69_844_417_560_400_060
    print(f'5 tetrahedral, index {anchor:,}, endpoint {endpoint:,}')
