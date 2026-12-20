"""Verify the first counter's additive rank using cyclic binary polynomials."""
from itertools import product
from math import gcd,prod
from fermat_phase_corrections import check,certify


def cyclic_rank(word, length):
    # Shift span in F_2[z]/(z^length + 1).
    b = (1 << length) + 1
    while word:
        if b.bit_length() < word.bit_length():
            b,word = word,b
        b ^= word << (b.bit_length()-word.bit_length())
    return length - b.bit_length() + 1


def run(prime_powers):
    ps = sorted(prime_powers)
    modulus = prod(p**prime_powers[p] for p in ps)
    for p in ps:
        certify(p)
        check(p%8 == 1)
    counts = [0]*modulus
    g = 3*pow(4,-1,modulus) % modulus
    for x in range(1,modulus):
        if gcd(x,modulus) == 1:
            y = x*x % modulus
            counts[y] += 1
            counts[g*y % modulus] += 1

    def square_tag(x):
        return sum(int(pow(x,(p-1)//2,p) == p-1) << i for i,p in enumerate(ps))

    flip = square_tag(3)
    check(flip.bit_count() & 1)
    masks = {tag:bytearray((modulus+7)//8)
             for tag in range(1 << len(ps)) if tag < tag ^ flip}
    for x,c in enumerate(counts):
        if gcd(x,modulus) != 1:
            check(c == 0)
            continue
        tag = square_tag(x)
        tag = min(tag, tag^flip)
        check(c == (1 << len(ps) if tag == 0 else 0))
        masks[tag][x//8] |= 1 << (x%8)
    words = [int.from_bytes(b,'little') for b in masks.values()]
    step = prod(p-1 for p in ps)//len(words)
    for choice in product((0,1), repeat=len(words)):
        w = sum(bit*word for bit,word in zip(choice,words))
        check(cyclic_rank(w,modulus) == sum(choice)*step)
    print("modulus, first rank, number of reads",modulus,step,1 << len(words))


if __name__ == "__main__":
    for factors in ({257:1},{65537:1},{17:1,73:1},{17:1,73:2},{17:1,41:1,89:1}):
        run(factors)
