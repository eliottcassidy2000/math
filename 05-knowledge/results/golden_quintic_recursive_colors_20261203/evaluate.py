"""Evaluate the canonical colored row, Dickson label transport, norms and prime tape."""
import argparse
from functools import lru_cache
from itertools import permutations, product

from colors import prefix_counts, projective_record
from hecke_color import is_prime, roots
from packet import cycle_lengths


@lru_cache(None)
def fibonacci_pair(k, p):
    """Return F_k,F_(k+1) modulo p by fast doubling."""
    if k == 0:
        return 0,1
    a,b = fibonacci_pair(k//2,p)
    even = (a*(2*b-a)) % p
    odd = (a*a+b*b) % p
    return (odd,(even+odd)%p) if k%2 else (even,odd)


@lru_cache(None)
def good_root_count(p):
    """The affine multiplier yields one fixed root unless it is a translation."""
    if p % 5 != 1:
        return 1
    residue, _ = fibonacci_pair((p-1)//5,p)
    return 5 if residue == 0 else 0


@lru_cache(None)
def residue_degrees(p):
    if p == 5:
        return (1,)
    residue = p % 5
    if residue in (2,3):
        return (1,4)
    if residue == 4:
        return (1,2,2)
    fixed = good_root_count(p)
    assert fixed in (0,5)
    return (1,)*5 if fixed else (5,)


@lru_cache(None)
def local_ideals(p, exponent):
    coeff = [1]+[0]*exponent
    for degree in residue_degrees(p):
        for j in range(degree,exponent+1):
            coeff[j] += coeff[j-degree]
    return coeff[exponent]


def ideal_count(n):
    total = 1
    p = 2
    while p*p <= n:
        exponent = 0
        while n % p == 0:
            n //= p
            exponent += 1
        if exponent:
            total *= local_ideals(p,exponent)
        p += 1
    return total * (local_ideals(n,1) if n>1 else 1)


# In vertex order 0..6, bit j of row i means i beats j.
# The two boards are the previously certified (1,2)-width PORTS construction.
BOARDS = (
    (14,124,24,16,1,93,29),
    (10,124,25,16,1,93,29),
)


def prime_tape(through):
    state = 0
    for p in range(2,through+1):
        if is_prime(p):
            f = 1 if p == 5 else good_root_count(p)
            carry,state = divmod(state+f,5)
            yield p,f,carry,state


def tape(cutoffs):
    output = {}
    state = 0
    for stop in sorted(set(cutoffs)):
        output[stop] = None
    stream = iter(prime_tape(max(output)))
    record = next(stream,None)
    for stop in output:
        while record is not None and record[0] <= stop:
            state = record[3]
            record = next(stream,None)
        output[stop] = state
    return output


def check():
    for p,sizes in [(2,[1,3]),(3,[1,8]),(5,[1,4,20]),(7,[1,16,16,16])]:
        measured = cycle_lengths(product(range(p), repeat=2),lambda pair: ((pair[0]+pair[1])%p,pair[0]))
        assert measured == sizes
    units = range(1,5)
    flags = list(product(range(5),units,units))
    group = list(product(units,units,range(5)))
    def flag_action(g, flag):
        scalar,a,b = g
        x,h,s = flag
        return ((a*x+b)%5,(scalar*h)%5,(a*s)%5)
    assert {flag_action(g,(0,1,1)) for g in group} == set(flags)
    assert cycle_lengths(flags,lambda f:flag_action((3,1,1),f)) == [20]*4
    for bit,board in enumerate(BOARDS):
        height = sum(all(board[a] & (1<<b) for a,b in zip(path,path[1:]))
                     for path in permutations(range(7)))
        assert height == 25+2*bit
    assert [ideal_count(n) for n in [1,8,9,15,112,113]] == [1,1,1,1,2,1]
    assert residue_degrees(11) == (5,) and residue_degrees(211) == (1,)*5
    assert all(good_root_count(p) == roots(p) for p in range(2,5000) if p!=5 and is_prime(p))
    assert tape([15,112,113]) == {15:0,112:3,113:4}
    print("Verified the four vector orbits, common 80-flag action, ideal counts, and prime tape.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("integers",nargs="*",type=int)
    parser.add_argument("--check",action="store_true")
    parser.add_argument("--prime-tape",type=int,metavar="N",
                        help="emit each labelled tournament through the given prime cutoff")
    args=parser.parse_args()
    if args.prime_tape is not None:
        if args.prime_tape < 0:
            parser.error("The cutoff must be nonnegative.")
        print("prime   fixed   carry   state   H    outgoing-neighbor masks")
        for p,f,b,r in prime_tape(args.prime_tape):
            print(f"{p:<7} {f:<7} {b:<7} {r:<7} {25+2*b:<4} {BOARDS[b]}")
    if args.check:
        check()
    if args.integers or (not args.check and args.prime_tape is None):
        inputs=args.integers or [2,3,5,7,8,9,15,112,113]
        if min(inputs)<1:
            parser.error("Positive lengths are required.")
        states=tape(inputs)
        print("n    A,B,C        end C   projective direction   exponent mod 5   ideals   tape")
        for n in inputs:
            a,b,c=prefix_counts(n)
            print(f"{n:<4} {str((a,b,c)):<13} {c-a:<7} {str(projective_record(a,b)):<22} "
                  f"{n%5:<15} {ideal_count(n):<7} {states[n]}")
