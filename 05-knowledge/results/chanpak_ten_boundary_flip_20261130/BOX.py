"""Integer coefficient enclosure for an E61 neighbour with 11 or 12 exterior vertices."""
from fractions import Fraction
from itertools import combinations, groupby
from math import comb, factorial
from functools import lru_cache

PERFECT = 2**60 * (2**61 - 1)

@lru_cache(None)
def run_probability(n):
    """Partition a monochromatic run into chunks of length at most five."""
    if n == 0:
        return Fraction(1)
    maxima = (1, 1, 1, 3, 5, 15)
    return min(run_probability(n-i) * Fraction(maxima[i], factorial(i))
               for i in range(1, min(5,n)+1))

def coefficient_box(size, upper):
    """Enclose coefficients of the bases, after dividing out their factorials."""
    top = 1 + min(upper, size-upper)
    lower = [0] * (top+1)
    higher = lower.copy()
    for positions in combinations(range(size), upper):
        word = [i in positions for i in range(size)]
        orders = Fraction(factorial(upper)*factorial(size-upper))
        for _, group in groupby(word):
            orders *= run_probability(len(list(group)))
        interior = sum(a and not b for a,b in zip(word,word[1:]))
        gaps = interior + (not word[0]) + word[-1]
        for omitted in range(interior+1):
            amount = int(orders)*comb(interior,omitted)
            if omitted % 2:
                lower[gaps-omitted] -= amount
            else:
                higher[gaps-omitted] += amount
    for j in range(1,top+1):
        step = factorial(j-1)
        lower[j] = -((-lower[j])//step)
        higher[j] //= step
    return lower,higher

def exact_count(lower,higher,width,target,first_max=None):
    """Branch only on coefficient integers compatible with the remaining interval."""
    top = len(lower)-1
    weights = [0] + [factorial(j-1)*j**width for j in range(1,top+1)]
    low_sums = [0]
    high_sums = [0]
    for j in range(1,top+1):
        low_sums.append(low_sums[-1]+lower[j]*weights[j])
        high_sums.append(high_sums[-1]+higher[j]*weights[j])
    def visit(j, remainder, first_partial):
        if not low_sums[j] <= remainder <= high_sums[j]:
            return 0
        if j == 1:
            first = first_partial + remainder
            return int(first_max is None or 1 <= first <= first_max)
        minimum = max(lower[j],-((high_sums[j-1]-remainder)//weights[j]))
        maximum = min(higher[j],(remainder-low_sums[j-1])//weights[j])
        return sum(visit(j-1,remainder-v*weights[j],first_partial+v*factorial(j-1)*j)
                   for v in range(minimum,maximum+1))
    return visit(top,target,0)

def verify_small_runs():
    """Compute the five tiny maxima directly from labelled tournaments."""
    from itertools import permutations
    for n, expected in enumerate([1,1,1,3,5,15]):
        edges=list(combinations(range(n),2))
        path_bits=[]
        for word in permutations(range(n)):
            mask=0
            value=0
            for a,b in zip(word,word[1:]):
                bit=1<<edges.index((min(a,b),max(a,b)))
                mask |= bit
                if a<b:
                    value |= bit
            path_bits.append((mask,value))
        maximum=max(sum((bits & mask)==value for mask,value in path_bits)
                    for bits in range(1<<len(edges)))
        if maximum != expected:
            raise ValueError((n,maximum,expected))

def main():
    verify_small_runs()
    for size in (11,12):
        for upper in range(size//2+1):
            lower,higher=coefficient_box(size,upper)
            # At exterior order 12 these are an explicitly retained region.
            # No conclusion about points in each retained interval is assumed.
            retain = {5:range(39,48),6:range(37,51)} if size==12 else {}
            retained = retain.get(upper,())
            tested = [d for d in range(1,130) if d not in retained]
            for width in tested:
                for target in (PERFECT-1,PERFECT+1):
                    if exact_count(lower,higher,width,target):
                        raise ValueError((size,upper,width,target))
            for width in retained:
                # r <= 5 would give zero coefficients at every higher base.
                # Width one has 13 vertices. Orienting six disjoint pairs
                # keeps at most one ordering per group of 64 permutations.
                for target in (PERFECT-1,PERFECT+1):
                    if exact_count(lower[:6],higher[:6],width,target,factorial(13)//64):
                        raise ValueError(("low growth base",upper,width,target))
            print(f"exterior {size}, smaller side {upper}, "
                  f"{len(tested)} widths excluded for both signs, retained {list(retained)}")

if __name__ == "__main__":
    main()
