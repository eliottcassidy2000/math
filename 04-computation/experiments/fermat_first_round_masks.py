"""First omitted masks for the unit aggregate and null word of one Nim round."""
from math import gcd,prod
from fermat_phase_corrections import FACTORS, certify, check


def mask_check(n):
    primes = FACTORS[n]
    for p in primes:
        certify(p)
    k = 1 << n
    modulus = (1 << k) + 1
    check(prod(primes) == modulus)
    H = sum((p-1) & (1-p) for p in set(primes))
    width = 1 << (H-1).bit_length()
    # Parity histogram of x = r-1 modulo width, over all units r.
    # A progression of multiples of d advances through every low word
    # once in a block of width, since d is odd.
    hist = bytearray(width)
    for subset in range(1 << len(primes)):
        d = prod(p for i,p in enumerate(primes) if subset >> i & 1)
        blocks,tail = divmod((modulus-1)//d,width)
        if blocks & 1:
            for i in range(width):
                hist[i] ^= 1
        for j in range(1,tail+1):
            hist[(d*j-1)%width] ^= 1
    step = 1
    while step < width:
        for i in range(width):
            if i & step:
                hist[i] ^= hist[i-step]
        step *= 2
    first = next(s for s in range(width) if hist[width-1-s])
    check(first == H-1)
    print("index, first mask, degree of term",n,first,k-first.bit_count())


def kernel_check(prime_powers):
    modulus = prod(p**e for p,e in prime_powers.items())
    counts = [0]*modulus
    units = 0
    for x in range(1,modulus):
        if gcd(x,modulus) == 1:
            units |= 1 << x
            counts[x*x % modulus] += 1
            counts[3*pow(4,-1,modulus)*x*x % modulus] += 1
    row = sum(1 << i for i,c in enumerate(counts) if c.bit_count() & 1)
    nonzero = (1 << modulus)-2
    unused = units ^ row
    nonunits = nonzero ^ units
    check(bool(unused) == bool(nonunits) == (len(prime_powers)>1))
    # Check the full cyclic convolution with both candidate vectors.
    output = [0,0]
    a = row
    while a:
        shift = (a & -a).bit_length()-1
        a &= a-1
        for i,b in enumerate((unused,nonunits)):
            output[i] ^= b << shift
    for b in output:
        check((b & (nonzero+1)) == (b >> modulus))
    print("modulus, occupied, unused, proper nonunits",
          modulus,row.bit_count(),unused.bit_count(),nonunits.bit_count())


if __name__ == "__main__":
    for n in range(3,9):
        mask_check(n)
    for factors in ({257:1},{17:1,73:1},{17:1,73:2},{17:1,41:1,89:1}):
        kernel_check(factors)
