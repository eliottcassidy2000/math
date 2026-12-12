"""Fold double-cut zero-error counts by their arithmetic section parameters."""
from argparse import ArgumentParser
from array import array
from collections import Counter
from fractions import Fraction


def cut_masses(g, endpoints, s, z, upper_width):
    n = len(g)
    counts = Counter()
    residues = Counter()
    signs = Counter()
    mask = (1 << upper_width) - 1
    powers = [3**m for m in range(n.bit_length())]
    for i, (weight, endpoint) in enumerate(zip(g, endpoints)):
        slope = powers[weight]
        intercept = s * endpoint - slope * ((s*i + z) // n)
        counts[weight, intercept] += 1
        residues[slope & mask, intercept & mask] += 1
        if upper_width <= 2:
            signs[slope & mask, intercept & 1] += 1
    def coincidence(table):
        return Fraction(3 * sum(v * (v-1) for v in table.values()), n*n)
    discordant = 0
    if upper_width <= 2:
        pairs = sum(count * signs[-slope & mask, flip ^ 1]
                    for (slope, flip), count in signs.items())
        discordant = Fraction(3 * pairs, n*n * (1 << (upper_width-1)))
    return coincidence(counts), coincidence(residues), discordant


def next_sections(g, endpoints):
    powers = [3**m for m in range(len(g).bit_length())]
    new_g, new_end = bytearray(), array('Q')
    for high_bit in (0,1):
        for m, b in zip(g,endpoints):
            value = b + high_bit * powers[m]
            parity = value & 1
            new_g.append(m + parity)
            new_end.append((value*(1+2*parity) + parity)//2)
    return new_g,new_end


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('width', type=int, choices=range(2,22))
    parser.add_argument('--denominator', type=int, choices=(1,9,27), default=1)
    args = parser.parse_args()
    s = args.denominator
    z = {1:0,9:2,27:14}[s]
    g,end = bytearray([0]), array('Q',[0])
    sums = [0,0,0]
    for r in range(1,args.width):
        g,end = next_sections(g,end)
        masses = cut_masses(g,end,s,z,args.width-r)
        sums = [x+y for x,y in zip(sums,masses)]
    print('width',args.width,'denominator',s,'permanent partial, same, swapped:',*sums)
    print('joint successful ordered triples',int((sums[1]+sums[2])*4**args.width))
