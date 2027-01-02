"""Exact counting bounds for the visible degree-six comparisons."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil, comb, factorial, isqrt, perm, prod

n = 2968
charts = 3250 * comb(57, 4)
shells = Counter(i*i+j*j+k*k for i, j, k in product(range(-8, 9), repeat=3)
                 if 0 < i*i+j*j+k*k <= 80)
assert sum(shells.values()) == n and max(shells.values()) == 120
counts = [1] + [0]*6
for size in shells.values():
    counts = [sum(counts[i-j]*comb(i, j)**2*size**(2*j) for j in range(i+1))
              for i in range(7)]
P = [Q(c, n**(2*j)) for j, c in enumerate(counts)]
assert P[1] == Q(5707, 275282)
print("Shell probabilities in trillionths, upper", [ceil(q*10**12) for q in P])


def packing(a, b):
    return max(a+3*b, 4*b)


def inflate(sites):
    return Q(n**sites, perm(n, sites))


def shift(u, v):
    low, high = sorted((u, v))
    return P[low]*Q(factorial(high), factorial(low))*Q(120, n)**(high-low)


def gain_cost(d):
    # g high repeated losses, a remaining shared losses, b shared noncentral gains
    terms = [shift(d-g, d-1) * shift(d-g-a, d-1-b) * Q(12, 5)**(2*(d-5-b))
             for g in range(2)
             for a in range(3-2*g+d-5+1)
             for b in range(d)]
    scale = 10**15
    return Q(1 + isqrt(int(max(terms)*scale**2)), scale)


u, v = gain_cost(5), gain_cost(6)
star = charts*n*(530+1768)*comb(6, 4)*inflate(48)*packing(u, v)**4
print("Gain-star leaf bounds in trillionths", ceil(u*10**12), ceil(v*10**12))
print("Gain-star failure upper in millionths", ceil(star*10**6))
assert star < Q(3606, 10**6)

k, A = 10, Q(12, 5)
assert A**198 >= 4**125


def coefficients(d):
    shape = [P[d-j]/P[d]/A**(2*j) for j in range(d+1)]
    lin = max(Q(0), shape[1]-1)
    quad = max([Q(0)]+[(shape[j]-1-j*lin)/comb(j, 2) for j in range(2, d+1)])
    assert all(z <= 1+j*lin+comb(j, 2)*quad for j, z in enumerate(shape))
    return [q*P[d]*(Q(1, 4) if d == 5 else 1) for q in (1, lin, quad)]


x, y, z = coefficients(5)
e, f, g = coefficients(6)
c0 = n*2652*packing(x/5, e/6)
c1 = (52*263*packing(y/5, f/5) + 2652*packing(y, f))/2
c2 = (20*packing(z/5, g/4) + 130*max(z/10, g/6))/2
expected = charts*inflate(12*k)*prod(c0+12*i*c1+comb(12*i, 2)*c2
                                    for i in range(k))
print("Expected weighted tuple count, upper", ceil(expected))

# A^x <= root^floor(16x) * (1+{16x}*(root-1)), by convexity.
root = Q(1056241441, 10**9)
assert root**16 >= A


def exp_upper(t):
    steps = 16*t
    i = int(steps)
    assert i >= 0
    return root**i * (1+(steps-i)*(root-1))


def repeat(m, r):
    return Q(k*r, m)-1+Q(comb(m-r, k), comb(m, k))


def ratio(m, a, h):
    total = 12*m-2*a
    low = repeat(m, 2)/2
    excess = (repeat(m, 9)-9*low)/7
    assert excess >= 0
    assert all(repeat(m, j) <= j*low+max(0, j-2)*excess for j in range(10))
    power = low*total + h*excess + Q(198*k*a, 125*m)
    return expected*exp_upper(power)/perm(m, k)


# Affine in a after replacing h by its upper bound.
size = max(ratio(155, a, Q(7*(12*155-2*a), 9)) for a in (0, 155))
trials = [(ratio(m, a, 14*m-4*a-673), m, a)
          for m in range(49, 155) for a in (0, min(m, (14*m-673)//4))]
deficit, mm, aa = max(trials)
print("155 misses, upper in millionths", ceil(size*10**6))
print("Deficit endpoint tests, worst m,a, upper in millionths",
      len(trials), mm, aa, ceil(deficit*10**6))
assert max(size, deficit) < Q(44, 1000)
# The stronger size test counts untouched sites against the old x+6u cut.
# m+u >=164 requires m>=129 and a<=210-6*(164-m).
untouched = max(ratio(m, a, Q(7*(12*m-2*a), 9))
                for m in range(129, 155)
                for a in (0, min(m, 210-6*(164-m))))
print("164 unchanged, upper in millionths", ceil(untouched*10**6))
assert untouched < Q(44, 1000)
failure = Q(950273, 10**6) + star + max(size, deficit, untouched)
print("Joint failure upper in millionths", ceil(failure*10**6))
assert failure < 1
mass = 2*(n-210)-672
good = mass//2
assert good == 2422
print("Changed readings, favorable centers, branches, labels per erased coordinate",
      n-163, good, ceil(good/56), ceil(good/53))
print("Visible cycles, erased-only cycles", 4*mass, 2*mass)

# Each removed retained branch removes one label class and at most 56 sites.
# If a smaller side exists with >=3 sites, the other side has size >=1071.
assert (good-5*56)//2 == 1071
vals = []
for b in range(6):
    for r in range(12, 278-b):
        if (277-b-r)**2 < 25*((good-56*b)//2):
            continue
        branch_labels = 2 if r == 12 else 1
        cost = ((53-b)*r + (3+b)*branch_labels
                - 2*r*r//5 + max(15, r))
        vals.append((cost, b, r))
assert min(vals)[0] > n-good
print("Cut comparisons and minimum missing cost (cost, deletions, classes)",
      len(vals), min(vals))
