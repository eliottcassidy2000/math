"""Matrix-free binary simplex differences and small Kuratowski flow matrices."""
from itertools import combinations, product
from math import comb, prod


def simplex_columns(degrees, power):
    axes = [range(d-1) for d in degrees]
    strides = [prod(d-1 for d in degrees[i+1:]) for i in range(len(degrees))]
    ticks = [i for i in range(power+1) if comb(power, i) % 2]
    for position in product(*axes):
        column = 0
        for tick in ticks:
            choices = []
            for x, d, stride in zip(position, degrees, strides):
                pair = [(x+tick) % d, (d-1+tick) % d]
                choices.append([stride*y for y in pair if y != d-1])
            for indices in product(*choices):
                column ^= 1 << sum(indices)
        yield column


def rank_binary(columns):
    basis = {}
    for v in columns:
        while v:
            pivot = v.bit_length()-1
            if pivot not in basis:
                basis[pivot] = v
                break
            v ^= basis[pivot]
    return len(basis)


def rank_prime(columns, p):
    basis = {}
    for column in columns:
        v = [x % p for x in column]
        for i in range(len(v)):
            if not v[i]:
                continue
            if i not in basis:
                scale = pow(v[i], -1, p)
                basis[i] = [(x*scale) % p for x in v]
                break
            coeff = v[i]
            v = [(x-coeff*y) % p for x,y in zip(v, basis[i])]
    return len(basis)


def rotated(d, i):
    v = [0]*(d-1)
    v[0] -= 1
    if i+1 < d-1:
        v[i+1] += 1
    return v


def graph_kernel_sizes(d, clique, p, steps):
    if clique:
        sites = list(combinations(range(d-1), 2))
    else:
        sites = list(product(range(d-1), repeat=2))
    columns = []
    for i,j in sites:
        ri, rj = rotated(d, i), rotated(d, j)
        v = [ri[a]*rj[b] - (ri[b]*rj[a] if clique else 0) for a,b in sites]
        columns.append([(int((a,b)==(i,j)) - y) % p for (a,b),y in zip(sites,v)])
    values = [[int(i==j) for j in range(len(sites))] for i in range(len(sites))]
    nullities = []
    for _ in range(steps):
        values = [[sum(c*entry for c,entry in zip(v,row)) % p for row in zip(*columns)]
                  for v in values]
        nullities.append(len(sites)-rank_prime(values,p))
    return nullities


if __name__ == "__main__":
    degrees = (2,3,6,18,36)
    dim = prod(d-1 for d in degrees)
    result = [dim-rank_binary(simplex_columns(degrees, t)) for t in range(1,6)]
    assert result == [170,340,502,664,664]
    print("Direct binary kernel dimensions on 5,950 coordinates:", result)
    for d, clique, p, lengths in [(3,False,3,[3,1]),(3,False,5,[1,1]),
                                    (5,True,3,[1,1]),(5,True,5,[5,1])]:
        measured = graph_kernel_sizes(d,clique,p,6)
        assert measured == [sum(min(t,s) for s in lengths) for t in range(1,7)]
        print("Clique" if clique else "Rectangle", d, "characteristic", p, measured)
