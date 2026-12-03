"""Exact tests of the first broken simplex radix and the four-carry calculation."""
from bisect import bisect_right
from collections import Counter
from functools import lru_cache
from fractions import Fraction
from itertools import product
from math import comb, gcd, isqrt, lcm, prod


def first_break(d):
    t = 2
    while d % t == 0:
        t += 1
    p = next(i for i in range(2, t + 1) if t % i == 0)
    block = t // p
    remainder = (d // block) % p
    return t, p, block, remainder


def greedy(amount, coins):
    count = 0
    for coin in reversed(coins):
        digit, amount = divmod(amount, coin)
        count += digit
    return count


def simplex_coins(d, t):
    return [comb(d + j, j) for j in range(t+1)]


def exact_loss(coins):
    a, b = coins[-2:]
    offsets = []
    for missed in range(a // gcd(a, b)):
        multiple = (missed*b+a-1)//a
        offsets.append(greedy(multiple*a-missed*b, coins[:-1])+missed-multiple)
    return max(offsets), offsets


def first_extension(d):
    t, p, block, r = first_break(d)
    coins = simplex_coins(d, t)
    old, a, b = coins[:-1], coins[-2], coins[-1]
    q = b//a
    delta = greedy((q+1)*a-b, old) - q
    h = r-1
    weights = []
    for i in range(1,t):
        n = p-1-i//block
        residue = (-r*(-1)**n*comb(h,n)) % p if n <=h else 0
        assert residue == ((p-r)*(a//old[i])) % p
        weights.append(Fraction(residue,i))
    predicted = Fraction(d,p)*(sum(weights)-Fraction(1,block))
    assert predicted == delta
    loss, offsets = exact_loss(coins)
    assert (loss == 0) == (r == 1 and block == 1)
    if r == p-1:
        assert loss == delta
    if delta>0:
        target = (q+1)*a
        assert b <= target < min(2*b,comb(d+t+1,t+1))
        assert greedy(target,coins) == q+1+delta
    return loss


def independent_dp():
    for d in range(2,23):
        t, _, _, _ = first_break(d)
        coins = simplex_coins(d, t)
        a,b=coins[-2:]
        den=a//gcd(a,b)
        if den*b>75000:
            continue
        # At least one maximizing height occurs here by the finite-gap formula.
        limit = den*b+a
        cost = [0]
        for n in range(1,limit+1):
            cost.append(1 + min(cost[n-c] for c in coins if c<=n))
        gap = max(greedy(n,coins)-opt for n,opt in enumerate(cost))
        assert gap == exact_loss(coins)[0]


def four_carries():
    d = 420
    t, _, _, _ = first_break(d)
    coins = simplex_coins(d,t)
    a,b = coins[-2:]
    assert a == 488761105565010 and b*2 == 107*a
    assert greedy(a//2,coins[:-1]) == 160
    assert exact_loss(coins)[0] == 107 and greedy(54*a,coins)==161
    factors = [106,85,71,61]
    half_digits = [53,42,35,30]
    total_counts = [0]*5
    weighted_gain_sum = 0
    for carries in product((0,1),repeat=4):
        choices = 1
        carry_in = 0
        for radix,digit,carry_out in zip(factors,half_digits,carries):
            with_carry = digit+carry_in
            choices *= with_carry if carry_out else radix-with_carry
            carry_in = carry_out
        carry_saving = sum((r-1)*v for r,v in zip(factors,carries))
        gain = carry_saving-(160+53-1)
        assert (gain>0) == (sum(carries)>=3)
        total_counts[sum(carries)] += choices
        weighted_gain_sum += max(0,gain)*choices
    assert sum(total_counts) == prod(factors)
    rate = Fraction(sum(total_counts[3:]),prod(factors))
    assert rate == Fraction(23202,73627)
    return rate


def greedy_blocks():
    for dim in (2,3,4):
        limit = 15000
        values = [1]
        while values[-1] < limit:
            j = len(values)
            values.append(comb(dim+j,dim))
        observed = [0]
        for n in range(1,limit):
            observed.append(1 + observed[n-values[bisect_right(values,n)-1]])

        @lru_cache(maxsize=None)
        def cumulative(b,x):
            if b==0:
                return 1
            return 1 + sum(cumulative(b-1,min(y,x)-v)
                           for v,y in zip(values,values[1:]) if v<x)

        counts=Counter(observed)
        for b in range(10):
            assert cumulative(b,limit)==sum(v for k,v in counts.items() if k<=b)

        # Find the next marked denomination by binary search on its index.
        marked = []
        total = 0
        for _ in range(9):
            def available(i):
                return comb(dim+i-1,dim)>total and comb(dim+i-1,dim-1)>total
            hi = 1
            while not available(hi):
                hi *= 2
            lo = 0
            while hi-lo>1:
                mid = (hi+lo)//2
                if available(mid):
                    hi=mid
                else:
                    lo=mid
            marked.append((hi,comb(dim+hi-1,dim)))
            total += marked[-1][1]
        cost_counts = Counter()
        heights = set()
        for enabled in product((0,1),repeat=len(marked)):
            picks = [(i,v) for flag,(i,v) in zip(enabled,marked) if flag]
            n = sum(v for _,v in picks)
            assert n not in heights
            heights.add(n)
            for i,v in reversed(picks):
                assert v<=n<comb(dim+i,dim)
                n -= v
            assert n==0
            cost_counts[len(picks)] += 1
        assert all(cost_counts[k]==comb(len(marked),k) for k in range(len(marked)+1))


def main():
    for d in range(1,15001):
        first_extension(d)
    independent_dp()
    greedy_blocks()
    rate = four_carries()
    print('First extension formula and classification verified through dimension 15000.')
    print('Dimension 420: 54 rows vs 161 greedy; failing fraction',rate)
    partial = sum(Fraction(1,p*lcm(*range(1,p))) for p in range(2,33)
                  if all(p%q for q in range(2,isqrt(p)+1)))
    error = Fraction(1,lcm(*range(1,33)))
    print('Density, with rigorous tail:',float(partial),'+ at most',float(error))


if __name__ == '__main__':
    main()
