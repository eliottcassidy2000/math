"""Enumerate every monomial in the integral model of the five-rank Jacobian ring."""
from collections import Counter
from functools import reduce
from itertools import product
from math import factorial, prod
from operator import xor

ranks = (2,3,6,18,36)
primes = (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61)
caps = tuple(d-2 for d in ranks)
heaps, grades = Counter(), Counter()
indices = {p: 0 for p in primes}
for exponents in product(*(range(cap+1) for cap in caps)):
    value = reduce(xor,exponents,0)
    heaps[value] += 1
    grade = sum((e+1)*(36//d) for e,d in zip(exponents,ranks))
    grades[grade] += 1
    degree = sum(exponents)
    coeff = factorial(degree) // prod(factorial(e) for e in exponents)
    for p in primes:
        if coeff % p:
            indices[p] = max(indices[p],degree+1)

assert sorted(heaps) == list(range(56)) and heaps[55] == 1
assert all(heaps[g] == 170 for g in range(32))
assert tuple(indices.values()) == (56,45,50,49,55,52,51,38,46,56,56,37,41,43,47,53,56,56)
moduli = [m for m in range(2,5951) if 5950 % m == 0]
uniform = []
for m in moduli:
    count = Counter()
    for j, n in grades.items():
        count[j % m] += n
    if all(count[r] == 5950//m for r in range(m)):
        uniform.append(m)
assert uniform == [5,7,17,35]
assert all(sum(j*n for j,n in grades.items() if j%5 == r) == 107100 for r in range(5))
print(f'{sum(heaps.values())} monomials, first missing nimber 56, uniform residue moduli {uniform}')

# Direct ranks in the physical graded monomial space, independently of the tensor rule.
from collections import defaultdict
basis = defaultdict(dict)
increments = defaultdict(list)
for e in product(*(range(cap+1) for cap in caps)):
    k = sum(e)
    basis[k][e] = len(basis[k])
    if k == reduce(xor,e,0):
        increments[k].append(e)

def physical_rank(k):
    total = 0
    for degree, sources in basis.items():
        targets = basis.get(degree+k, {})
        if not targets:
            continue
        pivots = {}
        for e in sources:
            image = 0
            for f in increments[k]:
                v = tuple(a+b for a,b in zip(e,f))
                if v in targets:
                    image ^= 1 << targets[v]
            while image and image.bit_length() in pivots:
                image ^= pivots[image.bit_length()]
            if image:
                pivots[image.bit_length()] = image
        total += len(pivots)
    return total

physical = [physical_rank(k) for k in range(57)]
assert all(physical[j]-physical[j+1] == heaps[j] for j in range(56))
print('Complete physical Jordan census:', {k:heaps[k-1]-heaps[k] for k in range(1,57) if heaps[k-1] != heaps[k]})
