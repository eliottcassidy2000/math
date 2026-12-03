"""Check the finite join, the four-greedy bound, and the final shell arithmetic."""
def octa(a):
    return (2*a**3+a)//3


def floor_index(n):
    high = 1
    while octa(high) <= n:
        high *= 2
    low = 0
    while high-low > 1:
        middle = (low+high)//2
        if octa(middle) <= n:
            low = middle
        else:
            high = middle
    return low


def gap(a):
    return octa(a+1)-octa(a)


def small_replay():
    rows = [octa(a) for a in range(1,floor_index(311)+1)]
    cost = [0]
    for n in range(1,312):
        cost.append(1 + min(cost[n-x] for x in rows if x <= n))

    def reachable(start, end):
        active = {x for x in rows if x <= start and cost[start-x] <= 6}
        for n in range(start+1,end+1):
            next_active = set()
            for s in active:
                for t in rows:
                    total = s if s == t else s+t
                    slots = 6 if s == t else 5
                    if total <= n and cost[n-total] <= slots:
                        next_active.add(t)
            active = next_active
        return active

    assert reachable(1,79) == {1,19}
    assert reachable(1,80) == set()
    assert 1 in reachable(80,311)


def upper_bounds():
    l6 = 26968026561990563371501905
    last = 3672058452828
    bound = l6
    values = []
    for _ in range(4):
        i = floor_index(bound)
        bound = gap(i)-1
        values.append(bound)
    assert values == [235680478882463164,999936980280,262044724,1073112]
    assert floor_index(values[-1]+11580) == 117
    highest_gap = gap(117)
    max_overshoot = 11580+highest_gap-1
    assert max_overshoot == 39192
    mask = (1 << (max_overshoot+1))-1
    layer = 1
    for _ in range(5):
        prev = layer
        for i in range(1,floor_index(max_overshoot)+1):
            layer |= (prev << octa(i)) & mask
    assert layer >> 11580 == (1 << (max_overshoot+1-11580))-1
    assert octa(8) == 344
    assert gap(1000) > max_overshoot + 344
    assert gap(last) + max_overshoot + 344 <= l6
    assert gap(last+1) > l6
    assert octa(1000)+344 <= l6
    endpoint = octa(last+1)+l6
    assert endpoint == 33009389964379308197460551297024665374
    print('Four greedy remainder ceilings:', values)
    print('Negative side lies in [11,580, 39,192].')
    print('Largest old-index slack:', l6-gap(last))
    print('Final coherent endpoint:', endpoint)


if __name__ == '__main__':
    small_replay()
    upper_bounds()
