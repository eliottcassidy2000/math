"""Square lower bounds for regular group charts and for two blocks of 28."""
from math import comb


def floor_for(kernel, zero_sum):
    """Minimize the quotient route-collision bound over good-edge counts."""
    bounds = []
    total = comb(57, 2)
    direct_occupancy = int(zero_sum)
    for good in range(total + 1):
        bad = total - good
        degree, remainder = divmod(2 * good, 57)
        wedges = 57 * comb(degree, 2) + remainder * degree
        degree_squares = 2 * wedges + 2 * good
        if degree_squares > good * (57 + kernel - direct_occupancy):
            continue
        residual = max(0, wedges - good * (kernel - direct_occupancy))
        if residual > 55 * bad or bad == 0:
            continue
        per_bin, remainder = divmod(residual, bad * kernel)
        collisions = max(bad, bad * kernel * comb(per_bin, 2) + remainder * per_bin)
        bounds.append((28 * (collisions + collisions % 2), good))
    return min(bounds)


def two_block_floor():
    """Use even degrees after switching the signed block graph."""
    bounds = []
    for negative_edges in range(comb(57, 2) + 1):
        half_degree, remainder = divmod(negative_edges, 57)
        row_sum = 56 - 4 * half_degree
        sum_squares = (57 - remainder) * row_sum**2 + remainder * (row_sum - 4)**2
        signed_sum = (sum_squares - 4 * negative_edges) // 2
        bounds.append((14 * max(signed_sum, 2 * negative_edges), negative_edges))
    return min(bounds)


if __name__ == '__main__':
    for kernel, zero in ((14, True), (8, True), (1, True), (1, False)):
        print(kernel, zero, floor_for(kernel, zero))
    print('two blocks', two_block_floor())
    assert floor_for(14, True)[0] == 22_008
    assert floor_for(8, True)[0] == 27_216
    assert two_block_floor() == (18_592, 664)
